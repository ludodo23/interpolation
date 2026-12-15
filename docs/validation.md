# Scientific validation / Validation scientifique

[Catalogue des tests / Test catalogue](test_catalogue.md) · [Résultats CI / CI results](test_results.md)

The catalogue is generated from Catch2 source declarations. The results page is generated from JUnit, detailed Catch2 XML and coverage artifacts of the CI run for the documented commit. Missing reports are explicitly unavailable. A passing test does not certify every possible input; durations are test runtimes, not controlled benchmarks.

Le catalogue est extrait des déclarations Catch2. Les résultats proviennent des rapports JUnit, XML détaillés Catch2 et de couverture de la CI du commit documenté. Un rapport absent n'est pas un succès. Les durées ne constituent pas des benchmarks contrôlés.

| Family / Famille | Scientific objective / Objectif scientifique | Source |
|---|---|---|
| Linear, quadratic | Nodal exactness, polynomial reproduction, extrapolation / Exactitude nodale, reproduction, extrapolation | test_linear.cpp, test_quadratic.cpp |
| Hermite, Catmull–Rom | Derivative consistency and continuity / Cohérence des dérivées et raccords | test_hermite.cpp, test_catmull_rom.cpp |
| Chebyshev | Approximation and derivative accuracy / Précision de l'approximation et des dérivées | test_piecewise_chebyshev.cpp |
| Tensor products | Polynomial reproduction and mixed derivatives / Reproduction et dérivées mixtes | test_multilinear.cpp, test_tensor_lagrange.cpp, test_tensor_hermite.cpp |
| Simplex | Barycentric geometry and polynomial reproduction / Géométrie barycentrique et reproduction | test_simplex.cpp, test_simplex_lagrange.cpp |
| Splines | Boundary conditions, continuity, basis identities / Conditions de bord, continuité, identités des bases | test_splines.cpp, test_bspline.cpp, test_bsplines.cpp |
| IDW, RBF | Nodal accuracy, metric, rank and regularization / Exactitude nodale, métrique, rang et régularisation | test_idw.cpp, test_rbf.cpp |
| Sparse grids | Node counts, convergence, budgets / Nombre de nœuds, convergence, budgets | test_sparse_grid.cpp, test_adaptive_sparse_grid.cpp |

These are validation objectives, not claims that every property has been exhaustively tested. Consult individual assertions for exact tolerances and reference values.

Ces objectifs ne constituent pas une preuve de couverture exhaustive. Consulter les assertions pour les tolérances et valeurs de référence exactes.

## Reproduce / Reproduire

Run Conan with Eigen enabled and disabled, then CTest in the configured build directory:

```sh
ctest --test-dir <build-directory> -C Release --no-tests=error --output-on-failure --output-junit test-results.xml
```

Record compiler, platform, configuration and commit. For convergence studies use independent evaluation points and report maximum and RMS error, sample count and observed order. For performance studies separate construction and evaluation, repeat measurements and report hardware. Convergence curves are generated separately from detailed Catch2 XML, not JUnit.


## Scientific protocols

The following checks use independent analytic references, not another call to the interpolator. Absolute tolerances apply to the stated domains and scalar double precision; they are not universal error bounds.

| Family | Reference and property | Absolute tolerance |
|---|---|---|
| Local 1D | Affine, quadratic and cubic polynomials on irregular knots in [-1, 2]; values and available derivatives | Values 1e-12; first 1e-11; second 1e-10 |
| Splines | Cubic with clamped/not-a-knot boundaries, quadratic with prescribed slope; natural curvature and periodic seam | Values 1e-11; first 1e-10; second 1e-9 |
| B-splines | Bernstein monomials x³ and x²y³ on unit domains; analytic derivatives | Values 1e-12; first 1e-11; second 1e-10 |
| Tensor Lagrange | (1+x²)(2+y³) on irregular axes; pure and mixed derivatives | Values 1e-10; first 1e-9; second 1e-8 |
| Simplex | Nonseparable quadratic on a skew triangle; affine field on adjacent triangles and rectilinear simplices | 1e-10 and 1e-11 respectively |
| IDW | Independent long-double inverse-square weighted mean; range and nodal exactness | 1e-12 off nodes |
| RBF | Affine reproduction with polynomial augmentation (Eigen) | 1e-10 |
| Sparse grids | Affine field on [-2,3] × [1,7], fixed and adaptive grids | 1e-10 |

### Convergence protocol

For f(x)=exp(x) on [0,1], use uniform meshes of 4, 8 and 16 intervals. Sample each interval at relative positions 0.23, 0.51 and 0.79. The error E is the maximum absolute difference over these 3n points, not a certified supremum. Hermite receives exact analytic derivative samples.

The observed order is log2(E(n)/E(2n)). Expected orders are 2, 3, 4 and 6 for linear, quadratic, cubic Hermite and quintic Hermite respectively; acceptance thresholds are 1.8, 2.7, 3.8 and 5.5. The thresholds allow finite-mesh effects and rounding. See [measured results](test_results.md) for revision-specific tables and plots.

To reproduce the detailed XML, run the built test executable:

```sh
test_interpolation "[scientific]" --reporter xml --success --out scientific-results.xml
```

These protocols are a subset of the full test suite; consult the source for additional cases and exact assertion tolerances.

### Cubic spline convergence

On [0,1], refine uniformly with n = 8, 16, 32 intervals. Use exp(x) for clamped (prescribed derivatives 1 and exp(1)) and not-a-knot splines, sin(pi*x) for the natural spline (zero endpoint second derivatives), and cos(2*pi*x) for the periodic spline (periodic values and derivatives). Endpoint samples are made exactly compatible for the last two references. Measure maximum absolute error at fractions 0.23, 0.51, 0.79 of every cell. The theoretical order is four, with an observed threshold of 3.5 for each refinement. Compatible references avoid conflating boundary-condition effects with approximation order. Tables and plots are generated from CI measurements in [the results](test_results.md).

### Tensor Hermite convergence

On [0,1] × [0,2], use f(x,y) = exp(x+y/2). Exact mixed nodal derivatives of order (a,b) are 2^(-b) f(x,y). For bicubic and biquintic degrees, supply orders 0 through 1 and 0 through 2 respectively on each axis, with the last axis varying fastest in nodal data. Refine both axes simultaneously with n = 4, 8, 16 intervals per axis. The theoretical orders are 4 and 6, with observed thresholds of 3.8 and 5.5.

To isolate the effect of reconstruction, repeat with from_values, without supplying derivatives, for n = 8, 16, 32. Local three- and five-node Lagrange stencils give expected interpolation orders of 3 and 5, with thresholds of 2.7 and 4.5. In both experiments, measure maximum absolute error at nine interior points per cell, the Cartesian product of fractions 0.23, 0.51, 0.79. The refinement parameter h = 1/n is normalized: physical steps are h and 2h. Thresholds are test criteria, not universal guarantees. See [measured results](test_results.md).

### Data conditioning

On knots 0, 0.001, 0.1, 0.7, 1, perturb exp(x) samples alternately by ±1e-6. Convex linear interpolation weights imply a maximum amplification of one inside the domain. The test also compares the change with the exact affine combination, using an absolute rounding allowance of 2e-15.

For quadratic Lagrange use knots 0, h, 1 with h = 0.1, 0.01, 0.001, 0.0001 and evaluate at q = 0.5. The analytic weights are

$
\ell_0=(q-h)(q-1)/h,\quad
\ell_1=q(q-1)/(h(h-1)),\quad
\ell_2=q(q-h)/(1-h).
$

Choose nodal perturbations with the signs of the weights and amplitude 1e-6. The absolute output change divided by the input amplitude must reproduce the local Lebesgue function, the sum of absolute weights, within relative tolerance 1e-12. This is neither a matrix condition number nor the global maximum over the domain. Large amplification is expected as knots cluster. [Measured results](test_results.md) are generated from CI reports.

### Robustness under coordinate scaling

In one dimension, use normalized knots -1, 0, 1, 2 multiplied by s = 2^k, with k = -500, -250, 0, 250, 500. Nodal values are given by f(st) = 1 + 2t. Check the interpolated value and normalized derivative s I'(st) = 2 at nine points, with absolute tolerance 1e-12. The normalized derivative must be finite. Knots -DBL_MAX and DBL_MAX must be rejected with a runtime_error: their width is not representable even though the coordinates are finite.

In two dimensions, use axes (0, s, 2s, 3s), with s_x = 2^k and s_y = 2^(-k), for k = -200, -100, 0, 100, 200. For multilinear and anisotropic tensor Lagrange interpolators of degrees (2, 3), reproduce the affine field f(x,y) = 1 + 2x/s_x - 3y/s_y and normalized gradients (2, -3). Sample the Cartesian product of normalized coordinates 0.25, 1.25, 2.75. Absolute tolerances: 1e-11 for values and 1e-10 for normalized gradients. Scales are chosen to keep squared inverse widths representable. These tests do not guarantee robustness for all finite coordinates.


### Extrapolation regression protocol

The regression suite complements the interior scientific tests with independent exterior references. At an endpoint e, the constant extension is f(e), with zero exterior derivatives; the tangent extension is f(e)+(x-e)f'(e), with slope f'(e) and zero curvature. Polynomial extension continues the reference polynomial, while Throw rejects exterior queries, including derivatives. At the endpoint itself, the interior derivative convention applies.

| Family | Reference and probes | Comparison tolerance |
|---|---|---|
| Quadratic and cubic splines (clamped, not-a-knot) | 1+2x+3x² and 1+2x+3x²+x³; knots 0, 0.25, 1.25, 2; endpoints and exterior distances 0.25, 1; all four modes | Catch2 Approx margins 1e-11 for values/slopes, 1e-10 for curvature |
| Cubic and quintic Hermite | Existing analytic cubic/quintic references; knots -1.5, -0.5, 0, 2.5; endpoints and exterior distances 0.125, 0.5; tangent and strict modes complement existing tests | Approx margin 1e-10 |
| Quadratic B-spline | Bernstein coefficients (1, 1.5, 3) on [0,1], representing 1+x+x²; endpoints and exterior distances 0.25, 1; all modes | Absolute 1e-12 |
| Biquadratic Lagrange | (1+x+x²)(1+y+y²) on [0,2]²; eight exterior face/corner probes from {-0.5, 0.5, 2.5}²; values, gradient and Hessian | Approx margin 1e-10 |
| Bicubic and biquintic Hermite | Same separable polynomial on [0,1]²; eight exterior probes from {-0.25, 0.25, 1.25}²; all nine partial orders (a,b), 0 through 2 per axis | Absolute 1e-10 |

For tensor methods, extend each one-dimensional factor independently, then multiply the corresponding analytic derivatives. In particular, tangent extension can retain nonzero mixed derivatives even when pure second derivatives along exterior axes vanish. Strict mode must reject the tested exterior derivative queries. Catch2 Approx margins coexist with its relative comparison criterion; they are not strict absolute bounds. See the [test catalogue](test_catalogue.md) and [CI results](test_results.md) for executed cases and outcomes.

## Coverage

Measured line, function and raw/filtered branch coverage is published in [CI results](test_results.md), from the same CI run and revision (Linux GCC Debug, C++14, without Eigen). Filtered branches exclude throw and unreachable branches. Passing test counts are not coverage measurements; coverage is not a proof of numerical correctness.
