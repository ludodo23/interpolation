# Piecewise Chebyshev interpolation

Requires optional Eigen 3.4 or newer compatible version. Enable with Conan
`-o "interpolation/*:with_eigen=True"` or CMake
`-DINTERPOLATION_WITH_EIGEN=ON`. The default is OFF; neither the class nor
Eigen headers are exposed when disabled. C++14 remains supported.

```cpp
#include <interpolation.hpp>
using P = interpolation::PiecewiseChebyshevInterpolator<double>;
auto p = P::approximate([](double x) { return std::sin(x); },
                        0., 10., 8, 1e-10);
double y = p.eval(2.);
double dy = p.derivative(2.);
```

Three construction paths:
* `fit(knots, x, y, degree)`: independent least-squares fits on prescribed
  intervals, with column-pivoted Householder QR and rank checks. Samples must
  be strictly increasing and each interval must contain at least degree+1
  samples. Shared boundary samples are included in both fits.
* `approximate(f, a, b, degree, atol, rtol, max_depth)`: interpolate at
  Chebyshev-Lobatto nodes, test on independent interior nodes, and bisect
  intervals until componentwise absolute/relative tolerance is met.
  Failure at maximum depth throws. This sampled criterion is not a
  mathematical uniform error bound and may miss unresolved oscillations.
* Direct construction from knots, one coefficient matrix per interval and
  a value prototype (for shape), suitable for imported polynomial data.

On interval [a,b], u=2(x-a)/(b-a)-1 and p=sum(c_k T_k(u)).
Matrix rows contain unhalved coefficients, columns contain value components.
Clenshaw recurrence evaluates the polynomial; derivative coefficients are
precomputed with the physical-coordinate chain rule. Values can be floating
point scalars or writable indexed vectors, including Eigen fixed and dynamic
vectors. Batch evaluation is supported.

Interior knots select the right segment, and the final endpoint selects the
last segment. Independent least-squares fits do not guarantee continuity.
Adaptive Lobatto interpolation shares endpoint values to roundoff, but
derivatives are not constrained to match. No C1/C2 guarantee is made.
Extrapolation supports constant extension, endpoint tangent, polynomial
continuation, or throwing outside the domain. Constant extension has zero
derivatives outside; tangent extension has zero second derivative.

The class owns immutable coefficient data and has no mutable search cache.
It is a standalone interpolator with eval/derivative/eval_batch/xdata
methods, not a subclass of the sample-based Interpolator<T> (which assumes
one sample per knot). xdata returns segment boundaries, not fitting samples.
