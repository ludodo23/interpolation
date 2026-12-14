# Interpolation — theory and C++ practice

[Version française](INTERPOLATORS.fr.md) · [API reference](api_reference.rst)

## Learning path

Read sections 1–3 for local polynomial methods, 4 for smooth global constructions, 5 for irregular samples, and 6 for high-dimensional approximation. The mathematical reference below is followed by worked exercises and implementation guidance. All named families are now implemented; historical issue references identify their development, not missing APIs.

### What problem are we solving?

Given samples (x_i,y_i), interpolation constructs a function S satisfying S(x_i)=y_i. Approximation instead minimizes a discrepancy, possibly with regularization. Neither can recover information absent from samples. Separate sampling error, model error and floating-point error. A small residual at nodes says nothing by itself about error between nodes.

For a smooth scalar function and distinct nodes, the degree-p Lagrange remainder is f^(p+1)(xi)/(p+1)! times the product of (x-x_i). This explains why reducing cell width improves accuracy under derivative bounds, and why high degree is not automatically better. On uniform grids linear interpolation has maximum error at most h^2 max|f''|/8. Hermite cubic with exact slopes has remainder f^(4)(xi)(x-a)^2(x-b)^2/24. These are local smoothness results, not universal guarantees for noisy data.

### Architecture and installation

The public header is include/interpolation.hpp. Public interpolators own or share data; core contains geometry, interval search, basis and numerical kernels. C++14 is sufficient. Eigen is optional for Chebyshev and fitting operations; no Eigen is needed for ordinary polynomial, simplex, spline, IDW or sparse-grid evaluation.

```sh
conan profile detect
conan build . -o "&:with_eigen=False"
conan build . -o "&:with_eigen=True"
```

With CMake, link the interpolation INTERFACE target; INTERPOLATION_WITH_EIGEN enables Eigen-dependent APIs. For standalone dependency-free use include the header and compile with C++14 or later. Do not mix macro configurations across translation units.

### Public API contracts

The stable API comprises documented public interpolators, aliases, search strategies, enums and utility functions in `interpolation`. Implementation details in `interpolation::core` are not independently stable, even when exposed through public type aliases. The 1.0 compatibility policy preserves documented signatures and semantics within the major version; bug fixes may correct erroneous results. Legacy boolean extrapolation overloads remain supported (true = Polynomial, false = None).

Shared knot and sample vectors must remain immutable through all aliases for the lifetime of the interpolator. Do not reassign a shared interval search while an interpolator retains it. Borrowed references require the underlying storage to remain alive. Concurrent const evaluation requires immutable data, thread-safe value operations and a thread-safe search strategy; assignment and destruction must not overlap evaluation.

Raw batch calls require nonnegative counts and valid input/output ranges of at least that count, without destructive overlap. Empty batches accept null pointers; nonempty batches reject null pointers. Output elements must already exist. An exception can leave a partially written output. For portable generic vector values, provide addition, subtraction and both scalar multiplication conventions (`T * double` and `double * T`), with equivalent results. Provide division by double when required. Individual algorithms may accept a smaller set of operations; existing right-multiplication-only types remain supported wherever sufficient. Some methods additionally require construction or component access. No universal default-construction guarantee is made.

Use identical INTERPOLATION_WITH_EIGEN, INTERPOLATION_ENABLE_TRACY, TRACY_ENABLE and INTERP_ERROR configurations across translation units. A custom INTERP_ERROR must not return. The default throws std::runtime_error for detected contract violations; allocation and user-defined operations may throw other exceptions.

Linear and Catmull-Rom expose analytic first and piecewise second derivatives. Interior knots select the right interval with the built-in search strategies; the final knot selects the last interval. This is a one-sided convention, not a claim of differentiability. Outside the domain, None gives constant extension, Linear uses endpoint slopes, Polynomial continues the boundary polynomial, and Throw rejects the query. Tensor extensions act axis by axis; multilinear Linear and Polynomial coincide. Linear simplex meshes reject None; higher-order simplex meshes accept only Throw and Polynomial. Rectilinear simplex selection uses local fractions, including outside the domain. Sparse-grid Linear and Polynomial both evaluate the hierarchical basis outside the domain. IDW and RBF have no extrapolation-mode parameter.

### Choosing a method

| Data | Recommended starting point | Reason |
|---|---|---|
| Ordered noisy samples | Linear | No overshoot inside a cell |
| Smooth trajectory with velocities | Cubic Hermite | Consistent position and derivative |
| Trajectory with acceleration | Quintic Hermite | C2 with shared derivatives |
| Smooth 1D table without slopes | Cubic spline | Global C2 |
| Smooth compact ephemeris | Piecewise Chebyshev | Spectral approximation |
| Rectilinear field | Multilinear | Convex local weights |
| Rectilinear field with derivatives | Tensor Hermite | Smooth shared traces |
| Unstructured mesh | Simplex | Explicit connectivity |
| Scattered measurements | IDW or RBF | No grid required |
| High-dimensional smooth function | Sparse grid | Fewer samples under mixed smoothness |

## Catalogue and implementation status

| Family | Dimension | Local data / coefficients | Regularity | Status |
|---|---|---|---|---|
| Linear | 1 | 2 values | C0 | Existing |
| Quadratic Lagrange | 1 | 3 values | C0 | Implemented (#31) |
| Cubic Hermite | 1 | 2 values + 2 slopes | C1 | Existing |
| Catmull–Rom | 1 | typically 4 values | C1 | Existing |
| Quintic Hermite | 1 | 2 values + first and second derivatives | C2 | Existing; validation #17 |
| Piecewise Chebyshev | 1 | p+1 coefficients per segment | Depends on fitting | Existing, Eigen-enabled |
| Multilinear | N | 2^N values | C0 | Implemented (#28) |
| Biquadratic | 2 | 9 values | C0 | [#29](https://github.com/ludodo23/interpolation/issues/29) |
| Bicubic Lagrange | 2 | 16 values | C0 | [#30](https://github.com/ludodo23/interpolation/issues/30) |
| Bicubic Hermite | 2 | 16 scalar DOFs | C1 | #30 |
| Tensor Lagrange | N | (p+1)^N values | C0 | Implemented (#33) |
| Linear simplex | N | N+1 values | C0 | [#32](https://github.com/ludodo23/interpolation/issues/32) |
| Higher-order simplex | N | binomial(N+p,p) values | C0 | [#34](https://github.com/ludodo23/interpolation/issues/34) |
| Tensor Hermite | N | 4^N or 6^N scalar DOFs | C1 or C2 | [#35](https://github.com/ludodo23/interpolation/issues/35) |
| Quadratic / cubic spline | 1 | piecewise coefficients | C1 / C2 | [#36](https://github.com/ludodo23/interpolation/issues/36) |
| B-spline | N | local (p+1)^N coefficients | Knot dependent | [#37](https://github.com/ludodo23/interpolation/issues/37) |
| Shepard / IDW | N | scattered neighbors | Kernel dependent | [#38](https://github.com/ludodo23/interpolation/issues/38) |
| RBF | N | centers and weights | Kernel dependent | [#39](https://github.com/ludodo23/interpolation/issues/39) |
| Sparse grid | N | hierarchical nodes | Basis dependent | [#40](https://github.com/ludodo23/interpolation/issues/40) |

Existing means present in the main header at the time of writing, not independently certified by this document. Regularity assumes conforming cells, consistent shared data and appropriate boundary conditions. C0 means continuous values; C1 and C2 mean continuous derivatives through the indicated order.

## One-dimensional interpolation

![Illustrative one-dimensional curves and bases](figures/one-dimensional.svg)

Let distinct increasing nodes be $x_i$, values $y_i$, cell width $h=x_{i+1}-x_i>0$, and $t=(x-x_i)/h$. Values may be scalar or vector; linear combinations are componentwise. Search is O(log M) by binary search for M nodes, or O(1) on a validated uniform grid. Fixed-degree evaluation is O(1) after search.

(course-en-linear)=
### Linear

{ref}`Version française <course-fr-linear>` · {ref}`C++ API <api-family-linear>`

$$
P(x)=(1-t)y_i+t y_{i+1}.
$$

Two nodes, exact affine reproduction, constant derivative $(y_{i+1}-y_i)/h$ and zero second derivative inside a cell. C0; slope generally jumps at knots. Convex combination inside the cell, so scalar bounds are preserved. Useful for robust tables and time series.

(course-en-quadratic)=
### Quadratic Lagrange

{ref}`Version française <course-fr-quadratic>` · {ref}`C++ API <api-family-quadratic>`

$$
P_2(x)=\sum_{j=0}^2 y_j L_j(x),\qquad L_j(x)=\prod_{k\ne j}\frac{x-x_k}{x_j-x_k}.
$$

The public class is `QuadraticInterpolator<T>` with the same shared-data and shared-search constructors as `LinearInterpolator<T>`, plus `derivative` and `second_derivative`. Interval i uses nodes starting at max(0,i-1); interior knots select the right interval. Constant extension has zero derivatives outside; Linear extends the endpoint tangent; Polynomial continues the boundary quadratic; Throw rejects outside queries.

Three distinct nodes, nonuniform spacing allowed. Exact degree-two reproduction; differentiate the basis for first and second derivatives. Local one-sided stencils at boundaries, deterministic stencil selection. C0 at shared interpolation knots, generally not C1. Can overshoot; useful for smooth local tables without supplied derivatives. Normalize local coordinates to improve conditioning.

(course-en-cubic-hermite)=
### Cubic Hermite

{ref}`Version française <course-fr-cubic-hermite>` · {ref}`C++ API <api-family-cubic-hermite>`

$$
P(t)=(2t^3-3t^2+1)y_i+(t^3-2t^2+t)hm_i+(-2t^3+3t^2)y_{i+1}+(t^3-t^2)hm_{i+1}.
$$

Here $m_i$ is the physical derivative with respect to x. Two endpoint values and slopes uniquely determine a cubic. Derivatives in t must be divided by h (or h squared for second derivatives). Exact cubic reproduction with exact slopes; C1 with shared slopes, not generally C2. No monotonicity guarantee. Useful for position/velocity trajectories.

(course-en-catmull-rom)=
### Catmull–Rom

{ref}`Version française <course-fr-catmull-rom>` · {ref}`C++ API <api-family-catmull-rom>`

A piecewise cubic Hermite construction with slopes estimated from neighboring samples. On uniform grids an interior slope is $(y_{i+1}-y_{i-1})/(2h)$. Nonuniform slope and endpoint rules must be documented separately; this uniform formula is not a specification of every implementation. Typically four samples per segment; C1 with consistent nodal slopes. No supplied derivatives, possible overshoot, and no general exact cubic reproduction. Useful for sampled smooth curves.

(course-en-quintic-hermite)=
### Quintic Hermite

{ref}`Version française <course-fr-quintic-hermite>` · {ref}`C++ API <api-family-quintic-hermite>`

The unique polynomial of degree at most five matching value, first derivative and second derivative at both endpoints. With $P(t)=\sum_{k=0}^5 a_k t^k$, set $a_0=y_i$, $a_1=hm_i$, $a_2=h^2s_i/2$ and solve the remaining three coefficients from $P(1)=y_{i+1}$, $P'(1)=hm_{i+1}$, $P''(1)=h^2s_{i+1}$. Six DOFs, exact quintic reproduction, C2 with shared derivatives. Useful for position/velocity/acceleration trajectories; sensitive to inaccurate derivatives and short intervals.

(course-en-chebyshev)=
### Piecewise Chebyshev

{ref}`Version française <course-fr-chebyshev>` · {ref}`C++ API <api-family-chebyshev>`

On each segment [a,b], map $u=2(x-a)/(b-a)-1$ and represent

$$
P(x)=\sum_{k=0}^p c_k T_k(u),\qquad T_0=1,\quad T_1=u,\quad T_{k+1}=2uT_k-T_{k-1}.
$$

$T_k(\cos\theta)=\cos(k\theta)$. Coefficients are unhalved in the current implementation. Clenshaw evaluation is O(p); derivative coefficients can be precomputed with physical-coordinate scaling. Lobatto nodes are $u_j=\cos(j\pi/p)$ for p>0. Interpolation at these nodes differs from least-squares fitting on arbitrary samples. Smooth analytic functions can converge rapidly with degree; nonsmooth functions benefit from subdivision. Independent fits do not guarantee C0 or derivative continuity. Adaptive error probes are estimates, not rigorous global bounds. Current implementation is guarded by INTERPOLATION_WITH_EIGEN. Useful for compact ephemerides and smooth function approximation.

## Rectilinear grids and tensor products

![Bilinear, biquadratic, bicubic and corresponding 3D stencils](figures/tensor-stencils.svg)

A rectilinear grid is a Cartesian product of strictly increasing axes. Spacing may differ between axes and between intervals. It is not a general curvilinear mesh. Flattening convention for new APIs: last axis fastest; check shape and stride overflow.

(course-en-multilinear)=
### Multilinear

{ref}`Version française <course-fr-multilinear>` · {ref}`C++ API <api-family-multilinear>`

Public API: `MultilinearInterpolator<T,N>`, `BilinearInterpolator<T>`, `TrilinearInterpolator<T>`. Construct with an array of axes and flattened values, or shared immutable `core::RectilinearGrid<N>` and values. `eval(point)`, `derivative(point,axis)`, `gradient(point)` and `eval_batch(points)` are available. Linear and Polynomial both continue the boundary multilinear cell (including cross terms when several coordinates are outside); None clamps each coordinate and zeroes its normal derivative outside; Throw rejects outside points. Interior knots use the right cell; the final knot uses the last cell. Gradient evaluation costs O(N 2^N). Shared data must not be mutated through external aliases.

For local coordinates $t_d\in[0,1]$ and corner multi-index $\epsilon\in\{0,1\}^N$,

$$
P(\mathbf{x})=\sum_{\epsilon} f_\epsilon\prod_{d=1}^N t_d^{\epsilon_d}(1-t_d)^{1-\epsilon_d}.
$$

Bilinear uses four corners, trilinear eight. Exact for polynomials affine in each coordinate separately (including xy or xyz), not just total-degree-one polynomials. C0 on a conforming grid; gradients generally jump at faces. Convex weights inside cells preserve scalar bounds. O(2^N) local values and nested evaluation; axis searches are additional. Applications: atmospheric, aerodynamic and physical lookup tables.

(course-en-tensor-lagrange)=
### Tensor Lagrange

{ref}`Version française <course-fr-tensor-lagrange>` · {ref}`C++ API <api-family-tensor-lagrange>`

Public API: `TensorLagrangeInterpolator<T,N,P>` for equal degrees, `AnisotropicTensorLagrangeInterpolator<T,P0,P1,...>` for different positive degrees. Aliases: `BiquadraticInterpolator`, `BicubicLagrangeInterpolator`, `TriquadraticInterpolator`, `TricubicInterpolator`. The stencil starts at clamp(i-floor((P-1)/2),0,M-P-1) on each axis (i is the containing interval, M the axis length). This convention need not coincide with the dedicated 1D quadratic class. The API provides eval, derivative, gradient, second_derivative (including mixed derivatives), partial with per-axis derivative orders 0–2, and batch evaluation. Linear extrapolation tensors the endpoint tangent extensions on outside axes; this includes mixed terms when multiple axes are outside. None clamps each outside axis, Polynomial continues the boundary polynomial, Throw rejects outside points. At knots use the right cell except at the final knot. Basis construction costs O(sum (P_d+1)^2); contraction costs O(product (P_d+1)).

For degree $p_d$ on axis d, define its local one-dimensional Lagrange basis $L_{d,j}$.

$$
P(\mathbf{x})=\sum_{j_1=0}^{p_1}\cdots\sum_{j_N=0}^{p_N} f_{j_1,\ldots,j_N}\prod_{d=1}^N L_{d,j_d}(x_d).
$$

| Degree per axis | 1D | 2D | 3D | 4D |
|---|---:|---:|---:|---:|
| 1 | 2 | 4 | 8 | 16 |
| 2 | 3 | 9 | 27 | 81 |
| 3 | 4 | 16 | 64 | 256 |
| 4 | 5 | 25 | 125 | 625 |
| 5 | 6 | 36 | 216 | 1296 |

Biquadratic and triquadratic use degree two; bicubic and tricubic use degree three. Exact reproduction of degree at most p_d in each axis. Partial derivatives replace the corresponding basis by its derivative. Local stencils must share compatible tangential traces for C0 across faces; no general C1 guarantee. Use normalized coordinates and stable basis evaluation; high degree and clustered nodes can cause oscillation and poor conditioning. Cost scales with the product of stencil sizes (plus basis construction and search). No mandatory Eigen.

(course-en-tensor-hermite)=
### Tensor Hermite

{ref}`Version française <course-fr-tensor-hermite>` · {ref}`C++ API <api-family-tensor-hermite>`

Implemented as `TensorHermiteInterpolator<T,N,R>` with R=1 (cubic) or R=2 (quintic). Aliases: `BicubicHermiteInterpolator`, `TricubicHermiteInterpolator`, `BiquinticHermiteInterpolator`, `TriquinticHermiteInterpolator`. Explicit data are node-major, with (R+1)^N entries per node; derivative multi-indices are flattened in base R+1, last axis fastest. For bicubic the order is f, fy, fx, fxy. Derivatives are physical, not normalized. `from_values(axes,values,mode)` estimates shared derivatives using local nonuniform Lagrange differentiation with 3 nodes per axis for cubic and 5 for quintic; mixed derivatives are formed by successive axis differentiation. This requires sufficient samples and does not guarantee exact reproduction of arbitrary cubic/quintic data. API: eval, derivative, gradient, second_derivative, partial (orders 0–2 per axis), eval_batch. Linear extension is the tensor product of endpoint tangents, None clamps, Polynomial continues the boundary cell, Throw rejects. Evaluation costs O((2(R+1))^N) after location. Explicit derivatives require only two nodes per axis.

Tensor products of endpoint Hermite bases use derivative data indexed by a multi-index $\alpha$. Cubic uses $\alpha_d\in\{0,1\}$, quintic uses $\alpha_d\in\{0,1,2\}$. Each corner derivative is multiplied by $\prod_d h_d^{\alpha_d}$ before applying normalized bases.

Bicubic Hermite needs f, fx, fy and fxy at each of four corners (16 DOFs); tricubic needs eight derivative combinations at each of eight corners (64 DOFs). In N dimensions cubic has 4^N DOFs and quintic 6^N. With exact derivatives, reproduction is exact in the corresponding tensor polynomial space. Shared consistent mixed derivatives give C1 or C2 across faces. Estimated derivatives may reduce accuracy; their nonuniform-grid rules must be specified. Useful for differentiable field maps and sensitivity calculations. Evaluation needs no Eigen.

(course-en-simplex)=
## Simplex interpolation

{ref}`Version française <course-fr-simplex>` · {ref}`C++ API <api-family-simplex>`

Linear implementation: `RectilinearSimplexInterpolator<T,N>` and its 3D alias `TetrahedralInterpolator<T>` use the Freudenthal subdivision. Sort normalized coordinates in descending order, breaking ties by axis index. Starting at the lower corner, successively advance along the sorted axes. The N+1 weights are 1-t_max, successive differences, and t_min. This produces a conforming subdivision without storing N! cells. Evaluation costs O(N log N) after axis searches, with N+1 sample values. None clamps coordinates; Linear and Polynomial extend the sorted boundary-cell formula (the selected simplex may change outside the grid); Throw rejects outside queries.

`SimplexInterpolator<T,N>` accepts explicit vertices, cell connectivity and vertex values. Aliases: `TriangularMeshInterpolator<T>` and `TetrahedralMeshInterpolator<T>`. `core::BarycentricMap<N>` precomputes a scaled inverse affine map with pivoting, rejecting numerically singular cells. Construction costs O(C N^3), point location O(C N^2) for C cells. Mesh conformity and non-overlap are caller preconditions, not globally validated. Shared-face ties select the first containing cell within a small barycentric tolerance. Throw is the default; Linear and Polynomial extend the cell minimizing the sum of negative barycentric coordinates (not Euclidean nearest-cell projection). None is rejected for explicit meshes. Both APIs provide eval, derivative, gradient and eval_batch. Gradients are piecewise constant inside cells and may jump at faces.

![Triangle and tetrahedron nodes of degrees one to three](figures/simplex-stencils.svg)

An N-simplex is the convex hull of N+1 affinely independent vertices: segment, triangle, tetrahedron, then higher-dimensional simplexes. For vertices $v_i$,

$$
x=\sum_{i=0}^N\lambda_i v_i,\qquad \sum_i\lambda_i=1.
$$

Solve the affine coordinate system for barycentric coordinates; inside the simplex all are nonnegative. Reject degenerate or numerically singular cells. Linear interpolation is $P=\sum_i\lambda_i f_i$, exact for affine functions, with constant gradient in each simplex. A rectilinear 3D cell can be partitioned consistently into six tetrahedra; an explicit unstructured mesh additionally requires point location and connectivity.

For degree p>=1, use barycentric lattice nodes $\lambda_i=\alpha_i/p$ with nonnegative integer multi-indices summing to p. A nodal basis is

$$
L_\alpha(\lambda)=\prod_{i=0}^N\prod_{j=0}^{\alpha_i-1}\frac{p\lambda_i-j}{\alpha_i-j},\qquad P=\sum_\alpha f_\alpha L_\alpha.
$$

| Total degree | Segment | Triangle | Tetrahedron | 4-simplex |
|---|---:|---:|---:|---:|
| 1 | 2 | 3 | 4 | 5 |
| 2 | 3 | 6 | 10 | 15 |
| 3 | 4 | 10 | 20 | 35 |
| 4 | 5 | 15 | 35 | 70 |
| 5 | 6 | 21 | 56 | 126 |

The number of nodes is $\binom{N+p}{p}$, compared with $(p+1)^N$ for equal-degree tensor products. These spaces differ: simplex polynomials have bounded total degree, tensor polynomials bounded degree per axis. C0 on conforming meshes with shared face nodes; higher derivative continuity is not automatic. Linear evaluation O(N) after barycentric coordinates; direct higher-order basis evaluation O(p times node count), plus location and coordinate transformation. High-degree equispaced nodes and sliver cells can be poorly conditioned. Applications: irregular spatial meshes, finite-element fields and tetrahedral lookup tables.

## Splines

(course-en-splines)=
### Quadratic and cubic interpolating splines

{ref}`Version française <course-fr-splines>` · {ref}`C++ API <api-family-splines>`

A spline is a piecewise polynomial with explicit continuity constraints. A quadratic spline uses $S_i=a_i+b_i(x-x_i)+c_i(x-x_i)^2$, matches samples and first derivatives across knots, and needs one additional boundary condition (e.g. prescribed initial slope). A cubic spline adds a cubic term, enforces continuity of first and second derivatives and requires two boundary conditions: natural (zero endpoint curvature), clamped (specified endpoint slopes), not-a-knot, or periodic with compatible endpoint values. Special cases with few nodes require explicit rules.

Standard cubic construction solves a tridiagonal system for nodal second derivatives (cyclic for periodic conditions); standard 1D construction and storage O(M), evaluation O(1) after search. Exact polynomial reproduction depends on boundary conditions; natural splines do not reproduce arbitrary cubics. Smoothness is C1 for quadratic and C2 for cubic, not necessarily monotonic. Useful for smooth tables and derivatives without supplied slopes.

(course-en-bsplines)=
### B-splines

{ref}`Version française <course-fr-bsplines>` · {ref}`C++ API <api-family-bsplines>`

For a nondecreasing knot vector $\tau$, the degree-zero basis is the indicator of $[\tau_i,\tau_{i+1})$. Cox–de Boor recursion:

$$
B_{i,p}(x)=\frac{x-\tau_i}{\tau_{i+p}-\tau_i}B_{i,p-1}(x)+\frac{\tau_{i+p+1}-x}{\tau_{i+p+1}-\tau_{i+1}}B_{i+1,p-1}(x).
$$

Zero-denominator terms are zero; define the right endpoint separately. $S(x)=\sum_i c_iB_{i,p}(x)$. Coefficients are not generally sample values: interpolation solves a collocation system, fitting solves a least-squares problem. Basis functions have local support, are nonnegative and form a partition of unity on the valid domain. Interior knot multiplicity m gives C^(p-m) regularity when m<=p; multiplicity p+1 permits discontinuity. De Boor evaluation costs O(p²) after span search; derivatives follow differentiated basis or coefficient recurrences. Tensor products extend to N dimensions with local product support. Optional Eigen supports coefficient fitting; evaluation does not require it. Applications: smooth field maps, approximation and geometry.

## Scattered data

![Scattered samples, radial neighborhoods and sparse grid](figures/scattered-sparse.svg)

A point cloud contains arbitrary distinct sample coordinates, not necessarily a grid. Validate dimensions, finite coordinates, duplicates and scaling; use a documented distance metric. Neighbor search is a separate concern from interpolation.

(course-en-idw)=
### Shepard / inverse distance weighting

{ref}`Version française <course-fr-idw>` · {ref}`C++ API <api-family-idw>`

$$
P(x)=\frac{\sum_i w_i(x)y_i}{\sum_i w_i(x)},\qquad w_i(x)=\|x-x_i\|^{-q},\quad q>0.
$$

At a sample return its value directly; conflicting duplicate samples are invalid. Positive normalized weights preserve scalar bounds. Reproduces constants but not generally affine functions. Global IDW is continuous at distinct nodes, smooth away from nodes for Euclidean distance; differentiability at nodes depends on q. Hard neighbor cutoffs may introduce discontinuities. O(KN) for K selected neighbors, plus search. Locality, scaling and power affect accuracy. Useful for irregular measurements and quick spatial estimates.

(course-en-rbf)=
### Radial basis functions

{ref}`Version française <course-fr-rbf>` · {ref}`C++ API <api-family-rbf>`

$$
P(x)=\sum_{i=1}^M w_i\phi(\|x-x_i\|)+q(x).
$$

Examples: Gaussian $\exp(-(\varepsilon r)^2)$, negative multiquadric $-\sqrt{1+(\varepsilon r)^2}$, inverse multiquadric $1/\sqrt{1+(\varepsilon r)^2}$, thin-plate $r^2\log r$ (zero at r=0), and compactly supported Wendland kernels with dimension-appropriate parameters. Polynomial augmentation q and side constraints depend on conditional positive definiteness and unisolvency.

For augmented interpolation solve the block system

$$
\begin{bmatrix}A&Q\\Q^T&0\end{bmatrix}\begin{bmatrix}w\\c\end{bmatrix}=\begin{bmatrix}y\\0\end{bmatrix},\quad A_{ij}=\phi(\|x_i-x_j\|).
$$

Exact nodal reproduction for a nonsingular unregularized system; regularization changes this property. Smoothness depends on kernel. Dense construction O(M³) time and O(M²) storage; evaluation O(MN) plus polynomial terms. Compact support and local methods can reduce cost. Shape parameters, coordinate scaling and rank diagnostics are essential. Optional Eigen for robust linear solves. Useful for scattered geophysical and simulation data.

(course-en-sparse-grid)=
## Sparse grids

{ref}`Version française <course-fr-sparse-grid>` · {ref}`C++ API <api-family-sparse-grid>`

For nested one-dimensional interpolation operators U_l, let $\Delta_l=U_l-U_{l-1}$, with U_0=0. An isotropic Smolyak interpolant is

$$
A_{q,N}=\sum_{\ell_d\ge1,\ |\ell|_1\le q}\bigotimes_{d=1}^N\Delta_{\ell_d}.
$$

The figure above uses a two-dimensional nested hierarchy with level sum at most four. Hierarchical surpluses can drive adaptive refinement; anisotropic index sets allocate more resolution to important axes. For standard dyadic nested grids, fixed dimension N and refinement level L, node counts typically scale as O(2^L L^(N-1)), versus O(2^(LN)) for full tensor grids. Actual accuracy depends on mixed smoothness and basis; no universal error or continuity guarantee. Evaluation cost depends on retained terms and local support. Useful for high-dimensional parameter tables and uncertainty studies. Basic evaluation needs no Eigen.

## Numerical contracts and validation

- Distinguish interpolation from approximation and exact reproduction from convergence rates.
- Validate finite coordinates, strictly increasing axes, dimensions, shape, degenerate cells and arithmetic overflow. Define treatment of nonfinite values explicitly.
- Existing extrapolation modes are None, Linear, Polynomial and Throw. For new tensor methods define per-axis clamping, tangent continuation, polynomial continuation and strict rejection; derivatives must match the extension. For unstructured domains, define outside-hull behavior explicitly rather than silently reusing axis rules.
- At derivative discontinuities define which one-sided derivative is returned. For clamped extensions the derivative normal to the clamped direction is zero outside.
- Test exact polynomial reproduction, nodal values, nonuniform grids, boundary cases, derivative finite differences, continuity, scalar/vector types, concurrent evaluation and optional Eigen configurations.
- Document construction cost separately from evaluation and search. Avoid unbounded stencil sizes in high dimensions.
- Proposed aliases and algorithms are not API commitments until implementation and review.

## Further reading

- C. de Boor, *A Practical Guide to Splines*, revised edition, Springer, 2001.
- G. E. Fasshauer, *Meshfree Approximation Methods with MATLAB*, World Scientific, 2007.
- H.-J. Bungartz and M. Griebel, “Sparse grids”, *Acta Numerica* 13 (2004), 147–269.
- L. N. Trefethen, *Approximation Theory and Approximation Practice*, SIAM, 2013.
- P. G. Ciarlet, *The Finite Element Method for Elliptic Problems*, North-Holland, 1978.

These are mathematical reading references, not claims of verified implementation equivalence.


### Higher-order simplex API

`SimplexLagrangeInterpolator<T,N,P>` uses straight-sided geometry and equidistant barycentric nodes indexed by nonnegative multi-indices alpha summing to P. `core::SimplexLagrangeBasis<N,P>::indices()` gives the ordering (descending lexicographic). Each cell supplies separate vertex connectivity and global nodal connectivity in this order. The basis is the product over j and k=0,...,alpha_j-1 of (P lambda_j-k)/(k+1). It reproduces total-degree P polynomials and has binomial(N+P,P) nodes. Gradients follow the product rule and affine barycentric derivatives. Shared face nodes must have consistent values and ordering; mesh conformity is a caller precondition. Only Throw (default) and Polynomial extensions are supported; polynomial extension selects the cell with least negative barycentric mass. Point location is a linear scan. High degrees on equidistant nodes can be ill-conditioned. Aliases: QuadraticTriangleInterpolator, CubicTriangleInterpolator, QuadraticTetrahedralInterpolator, CubicTetrahedralInterpolator.


### Spline API

`QuadraticSplineInterpolator<T>(x,y,initial_slope,mode)` propagates the endpoint slope using d[i+1]=2(y[i+1]-y[i])/h[i]-d[i]. `CubicSplineInterpolator<T>(x,y,SplineBoundary::Natural,mode)` solves for nodal second derivatives using a tridiagonal system. Select `NotAKnot` for equal third derivatives across the first and last interior knots (two nodes give a line, three a parabola), or `Periodic` for matching endpoint first and second derivatives. Periodic requires at least three intervals and identical endpoint values (caller precondition for generic T); it does not wrap queries. The clamped constructor takes left and right slopes instead of a boundary enum. All methods use normalized local polynomial coefficients, O(n) construction/storage and O(log n) evaluation. Periodic uses a cyclic tridiagonal rank-one correction. API: eval, derivative, second_derivative, xdata, eval_batch. All four extrapolation modes are supported; interior knots select the right interval. Generic values require multiplication by double and addition. No Eigen dependency.


### B-spline API

`BSplineInterpolator<T>(knots,degree,coefficients,mode)` represents a spline by control coefficients, not sampled values. The knot count is coefficient count + degree + 1; knots are finite, nondecreasing, multiplicity at most degree+1, and the base interval is [u[p],u[n]]. Interior knots use the right span and the upper endpoint the left span. `core::BSplineBasis` evaluates local Cox-de Boor weights and first/second derivatives; `eval_de_boor` provides independent evaluation. `TensorBSplineInterpolator<T,N>` accepts per-axis knot vectors and degrees, flattened coefficients with last axis fastest, analytic gradient and mixed derivatives. Basis evaluation is O(p^2), tensor contraction O(product(p_d+1)). All four extrapolation policies are supported. With Eigen enabled, `fit_bspline` performs scalar 1D collocation or overdetermined least squares using column-pivoted QR with rank checks and explicit knots. Generic vector and N-D fitting remain future work; coefficient evaluation does not require Eigen. No automatic knot selection or smoothing is implied.


### Tensor B-spline fitting

`core::BSplineBasis(knots,degree)` evaluates local Cox-de Boor basis weights and derivatives through order two. Knots are nondecreasing, multiplicity at most degree+1, and the base domain is [U[p],U[ncoeff]]. Interior knots select the right span, the upper endpoint the left span. `BSplineInterpolator<T>(knots,degree,coefficients,mode)` evaluates coefficients, not samples; `eval_de_boor` provides independent de Boor evaluation. `TensorBSplineInterpolator<T,N>` accepts per-axis knot vectors and degrees with last-axis-fastest coefficient layout, and exposes partial derivatives, gradient and mixed second derivatives. Local support uses p+1 coefficients per axis; continuity at an interior knot of multiplicity m is C^(p-m) when m<=p, otherwise discontinuity is possible. All four extension modes are supported. Optional Eigen functions `fit_bspline` and `fit_tensor_bspline<N>` fit scalar samples with column-pivoted QR, rejecting rank deficiency. Tensor fitting uses successive axis-wise solves on a Cartesian sample grid, not a dense Kronecker system. Explicit knots are required; automatic knot selection, smoothing penalties and vector-valued fitting are not included. Evaluation remains Eigen-free.


### Scattered data and IDW API

`core::ScatteredPointCloud<N>` owns finite distinct points and positive metric scales. Distances are Euclidean after dividing coordinate differences by the corresponding scales. Neighbor search is a deterministic linear scan with sorting (partial sorting for k nearest), ties by original index. `IDWInterpolator<T,N>` (alias `ShepardInterpolator<T,N>`) accepts a shared cloud or points, values and options. Options: power (default 2), neighbors (0 means all), radius (default infinity). Exact sample hits return the sample; other queries use normalized weights proportional to (nearest_distance/distance)^power to avoid overflow. Queries outside the convex hull are allowed; an empty radius neighborhood throws. Duplicate points must be consolidated by the caller. Generic values need addition and multiplication by double. Evaluation is read-only and supports batches. No spatial tree, hull test or derivatives are provided; hard neighbor/radius cutoffs may introduce discontinuities. No Eigen required.


### RBF API

`RBFInterpolator<T,N>` shares `core::ScatteredPointCloud<N>`. Options select Gaussian exp(-t^2), negative multiquadric -sqrt(1+t^2), inverse multiquadric 1/sqrt(1+t^2), thin plate r^2 log(r), signed polyharmonic orders 1–5, or Wendland C2 (1-t)^4(1+4t) for t<1 in dimensions <=3, where t=epsilon*r. Polyharmonic signs for orders 1,4,5 are negative; others positive. Thin plate and polyharmonic ignore epsilon. Polynomial augmentation uses scaled coordinates relative to the first point, total degrees up to two, with automatic minimum degree for conditionally positive definite kernels. Eigen-enabled `fit` solves the augmented dense system [K+lambda I,P;P^T,0] using column-pivoted QR with rank rejection. Generic values use a scalar solution operator applied to sample values; construction O(n^3), memory O(n^2), evaluation O(n) for fixed dimension and polynomial degree. Positive regularization smooths rather than exactly interpolates. Direct coefficient construction and evaluation need no Eigen. Polynomial powers and coefficients are exposed for serialization. Outside-hull evaluation is allowed. No sparse solver, local RBF, automatic shape selection or condition-number estimate is included.


### Hierarchical sparse grid API

`core::SparseGrid<N>(lower,upper,budget,costs,max_nodes)` constructs nested dyadic nodes on a box. Level zero contains both endpoints; positive levels contain odd multiples of 2^-level. The downward-closed Smolyak index set satisfies sum(cost[d]*level[d]) <= budget. Positive integer costs default to one. Nodes are ordered by weighted level, then lexicographic level/index enumeration. `SparseGridInterpolator<T,N>(shared_grid,values,mode)` computes hierarchical surpluses in this order; `from_function` samples a callable at each unique node. Evaluation sums tensor products of linear hat functions weighted by surpluses. It reproduces multiaffine functions and interpolates the supplied nodes up to floating-point rounding. None clamps coordinates; Throw rejects outside queries; Linear and Polynomial both continue boundary linear cells per axis. The current reference implementation scans all prior nodes during construction (O(M^2 N)), and all nodes during evaluation (O(M N)), with O(M N) storage. Budget is capped at 30 and default node limit is one million; practical construction limits are much smaller. Anisotropy is user-specified; adaptive refinement, higher-order bases and fast hierarchical transforms are future work. Accuracy benefits depend on mixed smoothness. No Eigen required.


(course-en-adaptive-grid)=
### Dimension-adaptive sparse grids

{ref}`Version française <course-fr-adaptive-grid>` · {ref}`C++ API <api-family-adaptive-grid>`

`AdaptiveSparseGridInterpolator<T,N>::from_function(lower,upper,f,options)` starts from an isotropic seed (initial_level=1), then expands the active level block with largest maximum absolute surplus. A child is sampled only when all immediate predecessors have been expanded. All sampled blocks contribute to the interpolant, including the active frontier. A custom norm overload supports generic vector values. Options include tolerance, maximum total level, maximum function evaluations and extrapolation mode. Diagnostics report evaluation count, sum of active block indicators and status (ToleranceReached, EvaluationBudget, LevelLimit). The indicator is heuristic, not a certified error bound: unsampled interactions or oscillations can be missed; increase initial_level and validate independently. A budget too small for the initial seed throws. Expansion is atomic with respect to the evaluation budget; the algorithm stops conservatively at the first selected block that cannot be expanded. This is dimension-adaptive rather than local spatial refinement. Construction remains quadratic in sampled node count, evaluation linear. No Eigen required.


## Worked C++ laboratory

All examples assume #include <interpolation.hpp> and using namespace interpolation;. Compile examples with the same Eigen configuration as the library.

### A two-dimensional lookup table

```cpp
using I = BilinearInterpolator<double>;
I::Axes axes{{{0., 2.}, {0., 3.}}};
I table(axes, {0., 3., 4., 7.});
auto v = table.eval({{1., 1.5}}); // 3.5
auto g = table.gradient({{1., 1.5}}); // (2,1)
```

The samples represent f(x,y)=2x+y. Last-axis-fastest means offset i*3+j for a grid with three y nodes; here there are two, so offset i*2+j. Locate each axis independently, normalize the cell coordinates, then contract the corner values. This separates geometry from value arithmetic and permits vector-valued samples. For f=xy, multilinear interpolation is still exact, but linear simplex interpolation generally is not.

### Cubic splines and boundary conditions

```cpp
CubicSplineInterpolator<double> s(
    {0., 1., 2.}, {0., 1., 8.}, 0., 12.);
auto v = s.eval(1.5); // 3.375
auto d = s.derivative(1.5); // 6.75
```

For f=x^3 the endpoint slopes are 0 and 12. The clamped spline reproduces the cubic. To derive the system, let M_i=S''(x_i), h_i=x_(i+1)-x_i and delta_i=(y_(i+1)-y_i)/h_i. Continuity of S' gives h_(i-1) M_(i-1)+2(h_(i-1)+h_i)M_i+h_i M_(i+1)=6(delta_i-delta_(i-1)). Natural endpoints set M=0; clamped endpoints substitute prescribed slopes. The code solves the tridiagonal system and stores normalized local coefficients. Compare with Natural: the endpoint curvature at x=2 is then forced to zero, unlike the true cubic.

### B-spline coefficients versus samples

```cpp
BSplineInterpolator<double> s({0,0,0,1,1,1},2,{0,0,1});
auto v = s.eval(.5); // .25
auto check = s.eval_de_boor(.5); // .25
```

This open quadratic knot vector produces the Bernstein basis. The three coefficients are not three sampled values at arbitrary abscissae. Cox-de Boor builds local basis weights; de Boor instead repeatedly blends coefficients. With Eigen, fit_bspline solves a collocation or least-squares system. Repeated knots reduce smoothness; the endpoint convention is the left limit at the upper bound.

### Irregular measurements

```cpp
using I = IDWInterpolator<double,2>;
I::Options o; o.power=2;
I s({{{0,0}},{{2,0}},{{0,2}}},{1,3,5},o);
auto v=s.eval({{1,1}}); // 3
```

All three distances are equal, so the weights are equal. A query exactly at a sample returns its value before any division. Axis scales must have meaningful physical units; mixing metres and seconds without scaling makes the metric arbitrary. For RBF fitting, replace I with RBFInterpolator<double,2>, choose a kernel and call I::fit(points,values,options) with Eigen enabled. Check rank, residual and held-out error separately. The current multiquadric and polyharmonic signs are specified in the RBF API section.

### High-dimensional sampling

```cpp
using I=SparseGridInterpolator<double,2>;
auto g=std::make_shared<I::Grid>(
    I::Point{{0,0}},I::Point{{1,1}},3);
auto s=I::from_function(g,[](const I::Point& p){
    return p[0]*p[0]+p[1]*p[1];
});
```

The grid has 37 nodes instead of 81 on the full level-3 tensor grid. A hierarchical surplus is the sampled value minus the current interpolant at the new node. The new basis equals one at its node and vanishes at earlier nodes. For adaptive sampling use AdaptiveSparseGridInterpolator and inspect diagnostics().status and evaluations. A small frontier indicator can miss unsampled interactions: for example a function vanishing on all seed nodes can still be large elsewhere.

## Scientific validation exercises

1. Reproduce constants, affine functions and the highest supported polynomial degree. Use exact derivatives where required.
2. On nonuniform grids compare analytic derivatives to centered finite differences away from knots. Vary the difference step to separate truncation and rounding.
3. For sin(x) on [0,1], halve the spacing and measure maximum error on an independent dense grid. Estimate order log(E_h/E_(h/2))/log(2).
4. Compare left and right limits at every interior knot; distinguish C0, C1 and C2. Never infer continuity from a single evaluation at a knot.
5. Test extrapolation separately: clamping is not tangent extension, and neither is a physical model outside the data domain.
6. Compare IDW and RBF on held-out points, varying scales and shape parameters. Check that regularization changes nodal residuals.
7. Compare sparse and full grids at equal sample budget and on independent points. Record construction time separately from evaluation time.

Use absolute plus relative tolerances, fixed random seeds, and report compiler, Eigen option and floating-point type. A passing test suite is evidence for tested cases, not certification for arbitrary inputs.
