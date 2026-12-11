# ARKStep benchmark

Configure SUNDIALS with `-DCMAKE_BUILD_TYPE=Release` and
`-DSUNDIALS_ENABLE_BENCHMARKS=ON`, with ARKODE enabled. Build and run:

```sh
cmake --build <build-dir> --target arkstep_benchmark
<build-dir>/benchmarks/arkstep/arkstep_benchmark [length [steps [repeats]]]
```

The defaults are `4096 1024 5`. Try lengths `32` for solver overhead,
`4096` for in-cache vector work, and `262144` for a larger working set.
Increase the timed step count or repeats until `seconds * repeats`
is at least 0.1 seconds on the faster build; then use identical arguments for
both builds. For a small vector, favor increasing steps over repeats to
amortize the timer and `ARKodeEvolve` call overhead.

The explicit ARKStep method solves a periodic, forced diffusion-decay system
with a fixed step size of `1/64`. Each run starts from the same initial state,
including a nonzero imaginary component in COMPLEX builds. The timer wraps one
`ARKodeEvolve` call per run, after an untimed startup step that performs deferred
solver initialization. The reported `seconds` is the mean wall time per timed
`ARKodeEvolve` call, each of which takes `steps` internal steps. Setup,
allocation, warm-up, and validation are excluded.

A successful invocation prints only `seconds=<value> check=<token>`. The token
contains the vector length, timed step count, timed RHS evaluation count, and
weighted means of the real and imaginary parts of the final state. Compare
tokens for identical arguments and matching precision and scalar type. The
driver also checks that the solver reached the exact internal endpoint without
extra or rejected steps, and that all repeats reproduce the first run.
