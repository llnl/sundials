#!/usr/bin/env bash
# SPDX-License-Identifier: BSD-3-Clause
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CACHE="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"
RATTLE_DSP="${RATTLE_DSP:-$HOME/rattle}"
MARCH="${RATTLE_MARCH:-x86-64-v3}"

if [ ! -d "$RATTLE_DSP/rattle" ] || [ ! -d "$RATTLE_DSP/proofs" ]; then
  echo "FAIL: RATTLE_DSP ($RATTLE_DSP) must point to a Rattle workspace containing rattle/ and proofs/." >&2
  echo "      Set RATTLE_DSP=/path/to/rattle and re-run." >&2
  exit 1
fi

BAZEL_COMMON_ARGS=(
  --override_module=rattle="$RATTLE_DSP/rattle"
  --override_module=rattle_dsp_proofs="$RATTLE_DSP/proofs"
  --disk_cache="$CACHE"
)
if [ -n "${JAVA_HOME:-}" ]; then
  BAZEL_COMMON_ARGS+=(--repo_env=JAVA_HOME="$JAVA_HOME")
fi

cd "$ROOT"
mkdir -p "$ROOT/build"
if [ -f "$ROOT/oracle/gen_oracle.cpp" ] && [ -f "$ROOT/oracle/SHA256SUMS.txt" ]; then
  MISSING_ORACLE=0
  while read -r _ fname; do
    if [ -n "$fname" ] && [ ! -f "$ROOT/oracle/$fname" ]; then
      MISSING_ORACLE=1
      break
    fi
  done < "$ROOT/oracle/SHA256SUMS.txt"
  if [ "$MISSING_ORACLE" -eq 1 ]; then
    echo "Generating missing oracle fixtures from oracle/gen_oracle.cpp..."
    g++ -O3 -std=c++20 -march="$MARCH" -fno-fast-math -ffp-contract=off \
        "$ROOT/oracle/gen_oracle.cpp" -lm -o "$ROOT/build/gen_oracle"
    (cd "$ROOT/oracle" && "$ROOT/build/gen_oracle")
  fi
fi

echo "[1/8] Checking frozen oracle SHA-256 digests..."
(cd oracle && sha256sum -c SHA256SUMS.txt)

echo "[2/8] Checking 0 axioms, proved = True, and 0 unsafe in sundials_kernels/src/..."
if grep -rnE '^\s*axiom\b|\bunproved\b|proved\s*=\s*False' sundials_kernels src proofs BUILD.bazel; then
    echo "FAIL: found forbidden axiom / unproved / proved = False"
    exit 1
fi
if grep -rn '\bunsafe\b' sundials_kernels/src/; then
    echo "FAIL: found literal 'unsafe' in sundials_kernels/src/"
    exit 1
fi

echo "[3/8] Running dup_scan.py against @rattle_dsp_proofs//dsp_core..."
DUP_OUT="$(python3 "$RATTLE_DSP/docs/dsp/tools/dup_scan.py" --min 2 --extra "$ROOT")"
if echo "$DUP_OUT" | grep -q "DUPLICATE"; then
    echo "$DUP_OUT" | grep "DUPLICATE"
    echo "FAIL: found DUPLICATE OF dsp_core"
    exit 1
fi

echo "[4/8] Running Bazel formal proofs & unit tests (//sundials_kernels:all)..."
bazel test "${BAZEL_COMMON_ARGS[@]}" --nocache_test_results //sundials_kernels:all

echo "[5/8] Building libsundials_rattle.so..."
bazel build "${BAZEL_COMMON_ARGS[@]}" //:sundials_bridge //:libsundials_rattle.so
mkdir -p build
cp -f bazel-bin/libsundials_rattle.so build/libsundials_rattle.so

echo "[6/8] Auditing C ABI exports (nm -D)..."
NM_OUT="$(nm -D build/libsundials_rattle.so)"
for sym in \
    sundials_rattle_wrms_norm_f64_base \
    sundials_rattle_wrms_norm_f64_opt \
    sundials_rattle_min_quotient_f64_base \
    sundials_rattle_min_quotient_f64_opt \
    sundials_rattle_constr_mask_f64_base \
    sundials_rattle_constr_mask_f64_opt; do
    if ! echo "$NM_OUT" | grep -qE " T ${sym}$"; then
        echo "FAIL: missing exported T symbol $sym"
        exit 1
    fi
done

echo "[7/8] Auditing disassembly (0 ud2 in all 6 kernels + AVX2 ymm in all 3 *_opt kernels)..."
for sym in \
    sundials_rattle_wrms_norm_f64_base \
    sundials_rattle_wrms_norm_f64_opt \
    sundials_rattle_min_quotient_f64_base \
    sundials_rattle_min_quotient_f64_opt \
    sundials_rattle_constr_mask_f64_base \
    sundials_rattle_constr_mask_f64_opt \
    sundials_kernels::wrms_norm_f64_base \
    sundials_kernels::wrms_norm_f64_opt \
    sundials_kernels::min_quotient_f64_base \
    sundials_kernels::min_quotient_f64_opt \
    sundials_kernels::constr_mask_f64_base \
    sundials_kernels::constr_mask_f64_opt; do
    DISASM="$(objdump -d --disassemble="$sym" build/libsundials_rattle.so)"
    if echo "$DISASM" | grep -q '\bud2\b'; then
        echo "FAIL: found ud2 in $sym"
        exit 1
    fi
done
for opt_sym in \
    sundials_kernels::wrms_norm_f64_opt \
    sundials_kernels::min_quotient_f64_opt \
    sundials_kernels::constr_mask_f64_opt; do
    DISASM="$(objdump -d --disassemble="$opt_sym" build/libsundials_rattle.so)"
    if ! echo "$DISASM" | grep -q '%ymm'; then
        echo "FAIL: missing AVX2 %ymm instructions in $opt_sym"
        exit 1
    fi
done

echo "[8/8] Compiling and running C++ FFI parity & benchmark harness (CPU0)..."
g++ -O3 -std=c++20 -march="$MARCH" -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror \
    -Iinclude c_harness/test_rattle_ffi.cpp -Lbuild -Wl,-rpath,"$ROOT/build" -lsundials_rattle -lm \
    -o build/test_rattle_ffi
taskset -c 0 ./build/test_rattle_ffi --oracle-dir oracle --rounds 5

echo "SUNDIALS RATTLECAGE ALL GATES PASSED"
