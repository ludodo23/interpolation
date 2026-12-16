# Public API inventory / Inventaire de l'API publique

Baseline for 1.0.0 / Référence pour la version 1.0.0.

This inventory supplements the bilingual manuals and the declarations in interpolation.hpp. / Cet inventaire complète les manuels bilingues et les déclarations de interpolation.hpp.

## Conventions

`X = shared_ptr<const vector<double>>`, `Y = shared_ptr<const vector<T>>`, `S = shared_ptr<IntervalSearch>`, `M = ExtrapolationMode`. Unless noted, the default mode is None. / Sauf indication contraire, le mode par défaut est None. Types are in namespace interpolation unless qualified. / Les types appartiennent à interpolation sauf qualification.

## Construction and factories / Construction et fabriques

| Class / Classe | Constructor arguments and factories / Arguments et fabriques |
|---|---|
| IntervalSearch | X; default deleted / défaut supprimé |
| BinarySearchInterval, UniformGridIntervalSearch | X |
| LinearCachedIntervalSearch | X; copy constructor and assignment / copie et affectation |
| Interpolator<T> | (X,Y,M), (Y,S,M); abstract / abstraite |
| LinearInterpolator<T>, QuadraticInterpolator<T>, CatmullRomInterpolator<T> | (X,Y,M), (Y,S,M), same with bool / mêmes avec bool |
| CubicHermiteInterpolator<T> | (X,Y,Y,M), (Y,Y,S,M); derivative samples / dérivées; same with bool |
| QuinticHermiteInterpolator<T> | (X,Y,Y,Y,M), (Y,Y,Y,S,M); first and second derivatives / dérivées premières et secondes; same with bool |
| PiecewiseChebyshevInterpolator<T> | (knots,coefficients,prototype,M); fit(knots,x,y,degree,M); approximate(f,a,b,degree,atol,rtol=0,max_depth=16,M); Eigen only / Eigen requis |
| MultilinearInterpolator<T,N>, AnisotropicTensorLagrangeInterpolator<T,Degrees...>, RectilinearSimplexInterpolator<T,N> | (shared grid,shared values,M), (Axes,vector<T>,M) |
| TensorHermiteInterpolator<T,N,R=1> | (shared grid,shared data,M), (Axes,vector<T>,M); from_values(Axes,vector<T>,M) |
| SimplexInterpolator<T,N> | (vertices,cells,values,M=Throw) |
| SimplexLagrangeInterpolator<T,N,P> | (vertices,cells,nodal connectivity,values,M=Throw) |
| QuadraticSplineInterpolator<T> | (x,y,initial_slope,M) |
| CubicSplineInterpolator<T> | (x,y,boundary=Natural,M), (x,y,left_slope,right_slope,M) |
| BSplineInterpolator<T> | (knots,degree,coefficients,M) |
| TensorBSplineInterpolator<T,N> | (Knots,Degrees,coefficients,M) |
| IDWInterpolator<T,N> | (shared cloud,values,Options), (points,values,Options,scales) |
| RBFInterpolator<T,N> | (shared cloud,weights,polynomial,Options); fit(shared cloud,values,Options), fit(points,values,Options,scales) with Eigen / avec Eigen |
| SparseGridInterpolator<T,N> | (shared grid,values,M); from_function(shared grid,f,M) |
| AdaptiveSparseGridInterpolator<T,N> | from_function(lower,upper,f,Options), from_function(lower,upper,f,norm,Options) |

Legacy bool: true = Polynomial, false = None. / Ancien paramètre booléen : true = Polynomial, false = None.

## Evaluation / Évaluation

All concrete interpolators provide const eval and vector-returning eval_batch. / Tous les interpolateurs concrets fournissent eval et eval_batch vectoriel const.

| Family / Famille | Additional public methods / Méthodes publiques supplémentaires |
|---|---|
| Interpolator base / base | search, xdata, ydata, from_bool, raw eval_batch (int count) |
| Five classic 1D families / cinq familles 1D classiques | derivative(double), second_derivative(double); Hermite check() |
| Chebyshev | derivative(double), second_derivative(double), raw eval_batch (int), xdata, coefficients(segment) |
| Quadratic and cubic splines / splines quadratiques et cubiques | derivative(double), second_derivative(double), xdata |
| BSpline | derivative(double), second_derivative(double), eval_de_boor, basis, coefficients |
| Multilinear | derivative(Point,axis), gradient, raw eval_batch (size_t), grid, ydata |
| AnisotropicTensorLagrange | derivative(Point,axis), second_derivative(Point,axis,axis), partial(Point,Orders), gradient, raw eval_batch (size_t), grid, ydata, stencil_size |
| TensorHermite | same as anisotropic / idem anisotrope; derivatives_per_node |
| Simplex, RectilinearSimplex | derivative(Point,axis), gradient |
| SimplexLagrange | derivative(Point,axis), gradient, basis |
| TensorBSpline | derivative(Point,axis), second_derivative(Point,axis,axis), partial(Point,Orders), gradient, basis(axis) |
| IDW | raw eval_batch (size_t), cloud, ydata |
| RBF | cloud, options, polynomial_powers, weights, polynomial_coefficients |
| SparseGrid | grid, surpluses |
| AdaptiveSparseGrid | diagnostics, nodes, surpluses |

## Aliases / Alias

- BilinearInterpolator, TrilinearInterpolator: MultilinearInterpolator<T,2/3>.
- TensorLagrangeInterpolator<T,N,P>: uniform degrees / degrés uniformes; BiquadraticInterpolator, BicubicLagrangeInterpolator, TriquadraticInterpolator, TricubicInterpolator.
- BicubicHermiteInterpolator, TricubicHermiteInterpolator, BiquinticHermiteInterpolator, TriquinticHermiteInterpolator: TensorHermiteInterpolator.
- TetrahedralInterpolator: RectilinearSimplexInterpolator<T,3>.
- TriangularMeshInterpolator, TetrahedralMeshInterpolator: SimplexInterpolator<T,2/3>.
- QuadraticTriangleInterpolator, CubicTriangleInterpolator, QuadraticTetrahedralInterpolator, CubicTetrahedralInterpolator: SimplexLagrangeInterpolator.
- ShepardInterpolator: IDWInterpolator.

## Exposed supporting types / Types auxiliaires exposés

Grid, Point, Axes, Orders, Map, Basis, Cell, NodalCell, Knots, Degrees, Cloud, Powers, Levels, Node, Options and Diagnostics are family-specific public names where declared public. / Ces noms sont publics selon la famille et leur déclaration.

The exposed contracts of core::RectilinearGrid, core::BarycentricMap, core::SimplexLagrangeBasis, core::BSplineBasis, core::ScatteredPointCloud, core::SparseGrid and inherited core::SplineSegments methods are part of the corresponding public interfaces. Other core implementation details are not independently stable. / Les contrats exposés de ces types et les méthodes héritées font partie des interfaces publiques correspondantes. Les autres détails de core ne sont pas indépendamment stables.

## Free functions and enums / Fonctions libres et énumérations

version(), lerp(a,b,t), clamp(value,lower,upper); Eigen-dependent fit_bspline and fit_tensor_bspline. ExtrapolationMode, SplineBoundary, RBFKernel, SparseGridStatus.

The header remains authoritative for exact C++ signatures, default arguments and nested member declarations. / Le header reste la référence pour les signatures C++ exactes, les arguments par défaut et les déclarations imbriquées.

## Public options and enumerators / Options et énumérateurs publics

| Type | Members and defaults / Membres et valeurs par défaut |
|---|---|
| IDWInterpolator::Options | double power=2; size_t neighbors=0; double radius=infinity |
| RBFInterpolator::Options | RBFKernel kernel=Gaussian; double epsilon=1; unsigned polyharmonic_order=3; int polynomial_degree=-1; double regularization=0 |
| AdaptiveSparseGridInterpolator::Options | double tolerance=1e-6; unsigned max_level=12; size_t max_evaluations=10000; unsigned initial_level=1; ExtrapolationMode mode=None |
| AdaptiveSparseGridInterpolator::Diagnostics | SparseGridStatus status=LevelLimit; size_t evaluations=0; double frontier_indicator=0 |
| ExtrapolationMode | None, Linear, Polynomial, Throw |
| SplineBoundary | Natural, Clamped, NotAKnot, Periodic |
| RBFKernel | Gaussian, Multiquadric, InverseMultiquadric, ThinPlateSpline, Polyharmonic, WendlandC2 |
| SparseGridStatus | ToleranceReached, EvaluationBudget, LevelLimit |

The RBF helper functions rbf_value and rbf_min_polynomial_degree belong to core, not the top-level public namespace. / Les fonctions auxiliaires RBF appartiennent à core et non à l'espace de noms public principal.

## Supporting type interfaces / Interfaces des types auxiliaires

| Exposed type / Type exposé | Public operations / Opérations publiques |
|---|---|
| RectilinearGrid | Axes, Point, Index, Cell; constructor(Axes); axes, shape, strides, size, flat_index, locate |
| BarycentricMap | Point, Vertices, Coordinates; constructor(Vertices); coordinates, derivative |
| SimplexLagrangeBasis | Index, Coordinates; default constructor; indices, size, weight |
| BSplineBasis | constructor(knots,degree); degree, size, lower, upper, knots, span, weights |
| ScatteredPointCloud | Point, Neighbor; constructor(points,scales=unit_scales()); unit_scales, validate, points, scales, size, distance, neighbors |
| SparseGrid | Point, Levels, Indices, Node; constructor(lower,upper,budget,costs=unit_costs(),max_nodes=1000000); unit_costs, nodes, size, lower, upper, budget, costs, normalize, basis |

IntervalSearch also exposes find(double), x(), xpointer(), and virtual destruction. / IntervalSearch expose aussi find(double), x(), xpointer() et un destructeur virtuel.

## Generic value requirements / Exigences sur les valeurs génériques

For portable values, implement copy construction and assignment, addition, subtraction, both scalar multiplication orders and scalar division where needed. Arithmetic results must be convertible to T; scalar multiplication by zero must preserve the value shape. The following table describes operation patterns in the current implementation, not a new compile-time concept or an exhaustive minimal constraint. / Pour des valeurs portables, fournir copie, affectation, addition, soustraction, les deux ordres de multiplication scalaire et la division scalaire si nécessaire. Les résultats doivent être convertibles en T ; la multiplication par zéro doit préserver la forme. Le tableau décrit les opérations actuelles, sans imposer de nouveau concept ni prétendre à une contrainte minimale exhaustive.

| Family / Famille | Arithmetic and construction notes / Notes arithmétiques et de construction |
|---|---|
| Linear, Quadratic, Hermite 1D, Catmull-Rom | Weighted sums and differences for derivatives; shared samples and derivative arrays. / Sommes pondérées et différences pour les dérivées ; échantillons et tableaux de dérivées partagés. |
| Multilinear, RectilinearSimplex | Weighted sums and scaled differences for gradients. / Sommes pondérées et différences mises à l'échelle pour les gradients. |
| TensorLagrange, TensorHermite, Simplex, SimplexLagrange | Weighted sums; tensor Hermite from_values also builds derivative samples by weighted sums. / Sommes pondérées ; from_values de Hermite tensoriel construit aussi les échantillons de dérivées par sommes pondérées. |
| QuadraticSpline, CubicSpline | Weighted sums and signed scalar weights; cubic construction solves scalar systems with generic right-hand sides. / Sommes pondérées et poids scalaires signés ; la construction cubique résout des systèmes scalaires à seconds membres génériques. |
| BSpline, TensorBSpline | Weighted sums of control coefficients; scalar-only Eigen fitting functions. / Sommes pondérées des coefficients de contrôle ; fonctions d'ajustement Eigen limitées aux scalaires. |
| IDW | Normalized weighted sums; no value norm needed. / Sommes pondérées normalisées ; aucune norme des valeurs nécessaire. |
| RBF | Weighted sums of coefficients; Eigen fit applies a scalar solution operator to generic samples. / Sommes pondérées des coefficients ; l'ajustement Eigen applique un opérateur de résolution scalaire aux échantillons génériques. |
| SparseGrid, AdaptiveSparseGrid | Weighted sums and hierarchical surplus subtraction; adaptive construction needs a scalar norm (custom overload for vectors). / Sommes pondérées et soustraction des surplus hiérarchiques ; la construction adaptative nécessite une norme à résultat scalaire (surcharge personnalisée pour les vecteurs). |
| PiecewiseChebyshev | Eigen component conversion and consistent value dimensions; coefficient matrices and prototype determine output shape. / Conversion des composantes Eigen et dimensions cohérentes des valeurs ; les matrices de coefficients et le prototype déterminent la forme du résultat. |

Raw batches assign to existing output objects. Vector-returning batches and gradient arrays have their own construction requirements; do not infer universal default-constructibility requirements from raw output storage. / Les lots bruts affectent des objets de sortie existants. Les lots retournant un vecteur et les tableaux de gradient ont leurs propres exigences de construction ; ne pas déduire une exigence universelle de construction par défaut du stockage de sortie brut.

## Exposed record layouts and free function signatures / Structures exposées et signatures libres

- RectilinearGrid::Cell: Index lower; Point fraction, width; array<bool,N> clamped; size_t offset.
- ScatteredPointCloud::Neighbor: size_t index; double distance.
- SparseGrid::Node: Levels levels; Indices indices; Point point.
- BSplineBasis::Weights: size_t first; vector<double> values.
- PiecewiseChebyshevInterpolator uses Eigen::MatrixXd for coefficient matrices; its Matrix, Vec and Segment names are private. / Les noms Matrix, Vec et Segment sont privés.

```cpp
inline const char* version();
template<typename T> constexpr T lerp(const T& a, const T& b, double t);
template<typename T> constexpr const T& clamp(const T& v, const T& lo, const T& hi);

// Eigen-enabled only / Eigen requis
inline BSplineInterpolator<double> fit_bspline(
    std::vector<double> knots, size_t degree,
    const std::vector<double>& x, const std::vector<double>& y,
    ExtrapolationMode mode = ExtrapolationMode::None);
template<size_t N> TensorBSplineInterpolator<double,N> fit_tensor_bspline(
    typename TensorBSplineInterpolator<double,N>::Knots knots,
    typename TensorBSplineInterpolator<double,N>::Degrees degrees,
    const std::array<std::vector<double>,N>& axes, std::vector<double> values,
    ExtrapolationMode mode = ExtrapolationMode::None);
```

clamp returns a borrowed reference to one of its arguments; do not retain it beyond the selected argument's lifetime. / clamp retourne une référence empruntée à l'un de ses arguments ; ne pas la conserver au-delà de la durée de vie de l'argument sélectionné.
