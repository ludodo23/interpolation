<img src="assets/wordmark.png" alt="Interpolation wordmark" width="320">

Scientific interpolation in a single C++14 header. Includes one-dimensional, tensor-product, simplex, scattered-data and sparse-grid interpolation methods. Eigen support is optional.

# Install

Copy `include/interpolation.hpp` into your project for header-only use (C++14 or later).

For a native CMake installation:

```bash
cmake -S . -B build -DBUILD_TESTING=OFF
cmake --build build --config Release
cmake --install build --config Release --prefix /path/to/install
```

Consumers can use `find_package(interpolation CONFIG REQUIRED)` and link `interpolation::interpolation`. See the [getting started guide](https://ludodo23.github.io/interpolation/en/getting_started.html) for configuration and Conan development instructions.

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
