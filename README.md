<img src="assets/wordmark.png" alt="Interpolation wordmark" width="320">

Scientific interpolation in C++14 headers. Supports one-dimensional, tensor-product, simplex, scattered-data and sparse-grid interpolation. The library is generic over value types, with optional Eigen integration.

# Install

For direct use, add `include/` to your compiler's include path and include `interpolation.hpp` (umbrella header). Modular headers live in `include/interpolation/` (`core.hpp`, `interp1d.hpp`, `interp2d.hpp`, `interp3d.hpp`, `interpnd.hpp`, `tensor.hpp`) and can be included individually. C++14 or later is required.

For a native CMake installation:

```bash
cmake -S . -B build -DBUILD_TESTING=OFF
cmake --build build --config Release
cmake --install build --config Release --prefix /path/to/install
```

For an installed CMake package, use:

```cmake
find_package(interpolation CONFIG REQUIRED)
target_link_libraries(my_target PRIVATE interpolation::interpolation)
```

The repository also provides a Conan 2 recipe for local package creation. Publication on Conan Center is not yet announced.

# Version

The package version is defined in the root `VERSION` file (single source of
truth, same pattern as `ode`). No version header is checked in: CMake
generates `interpolation/version.hpp` from `VERSION` at configure time and
Conan generates it at package time, both using `cmake/version.hpp.in`; the
generated header is installed and packaged. Direct header-only usage without
the generated header on the include path gets `INTERPOLATION_VERSION` =
"unknown".

# License 
This project is licensed under the CeCILL-C license.

See:
* LICENSE.fr (version française officielle) or https://cecill.info/licences/Licence_CeCILL-C_V1-fr.html for online version.
* LICENSE.en (official English translation) or https://cecill.info/licences/Licence_CeCILL-C_V1-en.html for online version.

# Documentation

Full documentation is available [here](https://ludodo23.github.io/interpolation/).

PDF manuals: [English](https://ludodo23.github.io/interpolation/en/interpolation-en.pdf) · [Français](https://ludodo23.github.io/interpolation/fr/interpolation-fr.pdf).


[Mathematical reference and interpolator catalogue](docs/INTERPOLATORS.md) — definitions, equations, stencils, regularity, numerical properties and roadmap.


## Theory and C++ courses / Cours de théorie et de pratique C++

- [English — Interpolation theory and C++ practice](docs/INTERPOLATORS.en.md)
- [Français — Théorie et pratique C++ de l'interpolation](docs/INTERPOLATORS.fr.md)
