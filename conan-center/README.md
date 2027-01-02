# Conan Center Index submission

This directory holds the cleaned, publishable Conan recipe for
[conan-center-index](https://github.com/conan-io/conan-center-index), kept
independent from the development recipe at the repository root (which drives
the internal CI with `tracy`/`asan`/`ubsan`/`coverage`/`perf` options).

Contents:

- `conanfile.py` — published recipe (header-library, downloads the upstream
  GitHub archive tag `v<version>`, only the public `with_eigen` option).
- `config.yml` — versions to publish.
- `test_package/` — consumer test (CMake `find_package`, version and license
  checks, build and run).

## Prerequisites before opening the PR

1. Create the GitHub tag matching the recipe version, e.g. `v0.4.0` — the
   recipe downloads `https://github.com/ludodo23/interpolation/archive/refs/tags/v<version>.tar.gz`.
   To target 1.0.0 instead (issue #70), bump `INTERPOLATION_VERSION` in
   `include/interpolation/core.hpp` (or `include/interpolation.hpp` before the
   header split), update `version` in `conanfile.py` and `config.yml`, then
   tag `v1.0.0`.
2. The license is declared as SPDX `CECILL-C`; confirm it passes the CCI
   license lint during review.

## Submit

1. Fork `conan-io/conan-center-index`.
2. Copy the content of this directory into `recipes/interpolation/all/`
   (`conanfile.py`, `config.yml`, `test_package/`).
3. Open the PR: CCI CI builds and tests the recipe automatically on its
   OS/compiler matrix.

## Local validation

```bash
conan create conan-center --test-folder conan-center/test_package
```

requires the `v0.4.0` tag to be pushed on GitHub first.
