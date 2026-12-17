# Getting Started — `interpolation.hpp`

> A lightweight, header-only C++ interpolation library by [Ludovic Andrieux](https://github.com/ludodo23).  
> License: CeCILL-C — use `interpolation::version()` to identify the installed version.

---

## Installation

This is a **header-only** library — no build step required. Just copy the file.

```bash
# Clone the repository
git clone https://github.com/ludodo23/interpolation.git
```

Add the repository’s `include/` directory to your compiler include path, then include:

```cpp
#include "interpolation.hpp"
```

> Requires **C++14** or later.

For an installed native CMake or Conan package, use:

```cmake
find_package(interpolation CONFIG REQUIRED)
target_link_libraries(my_target PRIVATE interpolation::interpolation)
```

---

## Key Concepts

The library is fully **generic** (`template <typename T>`): it works with `double`, `float`, or any custom vector type (Eigen, glm, etc.) provided the type satisfies the operations required by the chosen method. These can include addition, subtraction, scalar multiplication and division. Prefer types supporting both `T * double` and `double * T`. Keep shared sample storage immutable through all aliases.

---

## Linear Interpolation

```cpp
#include "interpolation.hpp"
using namespace interpolation;

auto x = std::make_shared<const std::vector<double>>(std::vector<double>{0.0, 1.0, 2.0, 3.0});
auto y = std::make_shared<const std::vector<double>>(std::vector<double>{0.0, 1.0, 4.0, 9.0});

LinearInterpolator<double> interp(x, y);

double val = interp.eval(1.5); // ≈ 2.5
```

Evaluate over a batch of points:

```cpp
std::vector<double> xs = {0.5, 1.5, 2.5};
auto ys = interp.eval_batch(xs);
```

By default, `ExtrapolationMode::None` extends the endpoint values as constants. Select `Linear` for tangent continuation, `Polynomial` for boundary-polynomial continuation, or `Throw` to reject out-of-domain queries. For linear interpolation, the two nonconstant continuations coincide:

```cpp
LinearInterpolator<double> extrapolated(x, y, ExtrapolationMode::Linear);
```

---

## Catmull-Rom Spline

Produces a smooth curve with **no need to supply derivatives** — slopes are estimated automatically from neighboring points.

```cpp
CatmullRomInterpolator<double> spline(x, y);

double val = spline.eval(1.5);
```

---

## Cubic Hermite Spline

Use this when you know the **exact derivative at each node**:

```cpp
auto slopes = std::make_shared<const std::vector<double>>(
    std::vector<double>{0.0, 2.0, 4.0, 6.0} // dy/dx at each node
);

CubicHermiteInterpolator<double> hermite(x, y, slopes);

double val = hermite.eval(1.5);
```

---

## Interval Search Strategies

The default strategy is `LinearCachedIntervalSearch`, which is efficient for sequential (monotonic) queries. You can override it:

| Strategy | Best for |
|---|---|
| `LinearCachedIntervalSearch` | Sequential / monotonic queries (default) |
| `BinarySearchInterval` | Random access, general purpose |
| `UniformGridIntervalSearch` | Uniformly spaced data — nominal O(1), binary fallback |

```cpp
// Binary search
auto binary = std::make_shared<BinarySearchInterval>(x);

// Uniform grid (requires uniform spacing)
auto uniform = std::make_shared<UniformGridIntervalSearch>(x);

// Pass a strategy to an interpolator supporting shared interval search
LinearInterpolator<double> binary_interp(y, binary);
LinearInterpolator<double> uniform_interp(y, uniform);
```

---

## Custom Types (e.g. Eigen)

```cpp
#include <Eigen/Dense>
using Vec3 = Eigen::Vector3d;

auto x = std::make_shared<const std::vector<double>>(std::vector<double>{0.0, 1.0, 2.0});
auto y = std::make_shared<const std::vector<Vec3>>(std::vector<Vec3>{
    Vec3(0, 0, 0), Vec3(1, 2, 3), Vec3(2, 4, 6)
});

CatmullRomInterpolator<Vec3> spline(x, y);
Vec3 val = spline.eval(0.5);
```

> Requirements depend on the interpolation method. Enable Eigen support when using the library’s optional Eigen-specific facilities.

---

## Check the Version

```cpp
std::cout << interpolation::version(); // library version
```

---

## Error Handling

The library throws `std::runtime_error` on invalid input (mismatched sizes, non-strictly-increasing x, null pointers, etc.).

You can override the error macro before including the header. The handler must not return, and the macro definition must be consistent across translation units:

```cpp
#define INTERP_ERROR(msg) myCustomHandler(msg)
#include "interpolation.hpp"
```

---

## Quick Reference

| Class | Description |
|---|---|
| `LinearInterpolator<T>` | Piecewise linear interpolation |
| `CatmullRomInterpolator<T>` | Smooth spline, auto-estimated slopes |
| `CubicHermiteInterpolator<T>` | Smooth spline, user-provided slopes |
| `BinarySearchInterval` | General-purpose interval search |
| `LinearCachedIntervalSearch` | Fast for sequential queries (default) |
| `UniformGridIntervalSearch` | Nominal O(1) for uniform grids, with binary fallback |
