# Benchmarks

Controlled performance measurements are not yet available for this commit. Unit-test durations are not benchmarks.

Future reports will separate construction and evaluation, record hardware, compiler, build flags, Eigen configuration, dataset size, repetitions, median and dispersion, memory and numerical error. Scaling studies will use identical inputs and accuracy targets.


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
