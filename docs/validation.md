# Scientific validation / Validation scientifique

[Catalogue des tests / Test catalogue](test_catalogue.md) · [Résultats CI / CI results](test_results.md)

The catalogue is generated from Catch2 source declarations. The results page is generated from JUnit artifacts of the CI run for the documented commit. Missing reports are explicitly unavailable. A passing test does not certify every possible input; durations are test runtimes, not controlled benchmarks.

Le catalogue est extrait des déclarations Catch2. Les résultats proviennent des rapports JUnit de la CI du commit documenté. Un rapport absent n'est pas un succès. Les durées ne constituent pas des benchmarks contrôlés.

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

Record compiler, platform, configuration and commit. For convergence studies use independent evaluation points and report maximum and RMS error, sample count and observed order. For performance studies separate construction and evaluation, repeat measurements and report hardware. These numerical studies are future additions; JUnit does not contain error curves.

## Coverage

Measured line and branch coverage is not yet available. Passing test counts are not coverage measurements.
