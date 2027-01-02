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

The recipe targets **1.0.0** (issue #70). The root `VERSION` file is the
single source of truth for the package version (same pattern as `ode`);
keep `version` here and in `config.yml` aligned with it. No version header
is checked in: `package()` generates `interpolation/version.hpp` from
`VERSION` using `cmake/version.hpp.in`.

## Prerequisites before opening the PR

1. Merge the header split and version bump so `main` carries version 1.0.0,
   then create the GitHub tag `v1.0.0` — the recipe downloads
   `https://github.com/ludodo23/interpolation/archive/refs/tags/v1.0.0.tar.gz`.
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

requires the `v1.0.0` tag to be pushed on GitHub first.
