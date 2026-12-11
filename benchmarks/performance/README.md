# Working-precision performance gate

Use `2ac52be0e111fc46df203d40ae2d98be1bf6faa6`, the pinned complex-integration
base, for both REAL and COMPLEX baselines. Compare each scalar kind only to
itself. The 1% gate applies to builds that enable only the working format;
use the same measurements for reporting, not gating, when extra formats are
enabled. The harnesses do not require changes to the baseline source.

## Build the comparison

Use a clean source checkout for each library. Run the following for baseline
and candidate, for each scalar kind, with separate build and install paths.
`harness_src` is this directory from one pinned benchmark checkout; use it
for both sides. Keep the compiler, flags, linkage, and enabled backends equal.

```sh
cmake -S "$library_src" -B "$library_build" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$prefix" \
  -DSUNDIALS_PRECISION=DOUBLE -DSUNDIALS_SCALAR_TYPE="$kind" \
  -DSUNDIALS_ENABLE_C_EXAMPLES=OFF -DSUNDIALS_ENABLE_CXX_EXAMPLES=OFF \
  -DSUNDIALS_ENABLE_EXAMPLES_INSTALL=OFF
cmake --build "$library_build" --parallel
cmake --install "$library_build"
cmake -S "$harness_src" -B "$harness_build" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$prefix"
cmake --build "$harness_build" --parallel
```

Set the install prefix at configure time rather than relocating installed
shared libraries afterward. Otherwise a harness may load the wrong library
or fail to load one (particularly on macOS).

Add `-DSUNDIALS_ENABLE_MPI=ON` to both library builds for MPIPlusX.
For CUDA, use matching CUDA toolchains, architectures, and execution policies;
this baseline supports CUDA vectors only in REAL. Do not substitute REAL CUDA
numbers for a COMPLEX baseline. The project also provides in-tree targets with
`-DSUNDIALS_ENABLE_BENCHMARKS=ON`; the existing cold-cache vector targets are
unchanged and remain useful for bandwidth characterization.

## Dedicated timing

1. Reserve the node. Pin CPU cores and MPI rank placement, use the same NUMA
   placement and GPU assignment on both sides, and lock CPU/GPU clocks where
   supported. Warm up the machine and avoid concurrent benchmarks, user jobs,
   and power or thermal throttling. Check a baseline-versus-baseline run first;
   if that cannot resolve 1%, fix the environment or collect more pairs.
2. Run `nvector_serial_batched`, `nvector_mpiplusx_batched` (with a fixed rank
   count), and `nvector_cuda_batched` where supported. For each `linear_sum`,
   `scale`, and `dot_prod_multi`, test lengths `10`, `1000`, `100000`, and
   `10000000` (local length per MPI rank). Calibrate batch calls once per case
   so even the faster side takes at least 1 ms per sample, then use that count
   on both sides. A batch warms the operands and does not clear cache between
   calls; at large sizes the working set may exceed cache. CUDA uses events;
   MPI reports the maximum rank elapsed time.
3. Run `arkstep_benchmark <length> <steps> <repeats>` as an end-to-end CPU
   check, e.g. with lengths `32`, `4096`, and `262144`. Calibrate for at least
   0.1 seconds of timed work per sample, with identical steps and repeats.
   The check token captures the fixed step sequence counters and numerical
   results; resolve any mismatch before interpreting performance.
4. Run at least 30 alternating AB/BA pairs **per case** and archive each JSON
   report. Record library and harness commit IDs, CMake caches, toolchain and
   driver versions, CPU/GPU models and clock settings, placement, MPI version,
   device architecture, and the exact commands with the results. Do not mix
   samples from different hardware or settings.

For example, with a batch calibrated to 100000 calls and a dedicated Linux core:

```sh
python3 "$harness_src/compare.py" \
  --baseline "taskset -c 2 $baseline_harness/nvector_serial_batched 10 100000 scale" \
  --candidate "taskset -c 2 $candidate_harness/nvector_serial_batched 10 100000 scale" \
  --pairs 30 > serial-real-scale-n10.json
```

The scripts accept quoted commands or JSON argument arrays and do not invoke
a shell. The checker compares the median of paired candidate/baseline ratios
using a 95% percentile bootstrap interval. A case passes only if the upper
bound is at most 1.01. A lower bound above 1.01 is a failure; a straddling
interval is inconclusive, not a pass. Exit codes are 0, 1, and 3 respectively;
2 means invalid input or measurement. Reanalyze with `compare.py --archive
<report.json>`. Shared CI or workstation timings are smoke results only.

## Per-PR timing triggers

```sh
python3 "$harness_src/signals.py" isa cuda baseline.cubin candidate.cubin
python3 "$harness_src/signals.py" isa amdgpu baseline.hsaco candidate.hsaco
python3 "$harness_src/signals.py" cpu \
  --baseline "$baseline_harness/nvector_serial_batched 10 100000 scale" \
  --candidate "$candidate_harness/nvector_serial_batched 10 100000 scale"
```

Feed the same kernel artifacts and target architecture to `cuobjdump` or
`llvm-objdump`. For AMDGPU, extract the device code object first. `--prepared`
accepts the tools' disassembly output instead of invoking them. The comparison
retains addresses and encodings, so even layout-only changes can trigger timing.
CPU mode uses Linux `perf stat` and counts whole-process user instructions,
including setup and warm-up. Use large enough batches to make startup a small
fraction of the count. An ISA difference or a count increase above 1% triggers
dedicated timing; neither is itself a time regression. An invalid or unavailable
signal does not establish a pass. Run dedicated timing at milestones and before
release regardless of the signals.
