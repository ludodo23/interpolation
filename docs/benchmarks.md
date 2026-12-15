# Benchmarks

Unit-test durations are not benchmarks. The measured results section, when available, is generated from same-revision CI evidence.

## Interval search and batch evaluation protocol

The existing Tracy workload is a correctness smoke test and a profiling aid, not a timing baseline. Measure uninstrumented Release builds separately.

- Binary search uses upper_bound (logarithmic search); cached search walks from an atomic last index (linear worst case, favorable locality); uniform search validates spacing at construction and uses arithmetic with a binary fallback when rounding prevents a valid bracket.
- Use exactly representable dyadic uniform knots on [0,1] and strictly increasing nonuniform knots on the same domain. Do not construct uniform search on nonuniform grids.
- Compare identical query arrays in ascending, descending and deterministic shuffled order. Include exact knots and endpoints in correctness checks; verify each interval against an independent bracket reference and each linear evaluation against an affine analytic function.
- Separate construction from evaluation. Allocate inputs and output buffers outside evaluation timing. Compare scalar evaluation writing to a preallocated buffer against the raw batch overload writing to the same-sized buffer.
- Vary knot and query counts independently. Warm up each workload, collect repeated steady-clock timings, report median and dispersion in ns/query (construction in ns/object). Validate results outside the timed region and retain observable outputs.
- Record revision, hardware, operating system, compiler, build type, Eigen configuration and workload parameters. Do not impose wall-clock thresholds on shared CI runners. Report measured results, not inferred speedups; do not infer general performance from the affine scalar workload alone.

### Reproduce the baseline

```bash
conan install . --build=missing -s build_type=Release -s compiler.cppstd=14
cmake --preset conan-release
cmake --build --preset conan-release --target benchmark_interpolation
ctest --preset conan-release -R benchmark_interpolation_smoke -V
```

Run the benchmark_interpolation executable from its build directory and redirect stdout to benchmarks.csv. The full run uses 65, 1025 and 4097 knots, 1025 and 16385 queries, seed 19001, one warmup and nine timed repetitions. The cached search retains its state between repeated sequences, including the wrap from the last query to the first. Construction measures search objects (32 per repetition), including allocation and validation, but not destruction or interpolator construction. Memory consumption is not measured; numerical accuracy is checked against an absolute tolerance of 1e-12 rather than reported as a measured error distribution.

## Tracy profiling

Configure a separate Release build with Conan:

```bash
conan install . --build=missing -s build_type=Release -o "&:tracy=True"
cmake --preset conan-release
cmake --build --preset conan-release
ctest --preset conan-release -R profile_interpolation_smoke -V
```

For an interactive capture, start a compatible Tracy 0.15.0 profiler and run the profile_interpolation executable from the build directory. Use the options below to wait for the connection and extend the capture. Named zones distinguish construction, three search strategies, scalar evaluation and batch evaluation. The smoke test checks an affine reference without requiring a profiler connection. Profiling overhead and smoke-test durations are not controlled benchmark measurements.

Internal zones are enabled by `INTERPOLATION_ENABLE_TRACY=1` in both development executables. Ordinary consumers need neither Tracy nor its headers. If enabling profiling manually, link TracyClient and use identical profiling definitions in every translation unit of the program to preserve the ODR. Fine-grained zones add overhead; disable Tracy for baseline timings.

From the directory containing the executable:

```bash
./profile_interpolation --wait-for-profiler --duration 30
./profile_interpolation --wait-for-profiler --iterations 1000
```

With no arguments, one workload runs without waiting. Duration (1 to 86400 seconds) starts after connection when requested. Combined limits stop at the first limit reached, after a complete iteration. Connection waiting is intentionally unlimited; Ctrl+C interrupts it.
