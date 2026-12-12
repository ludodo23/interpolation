# Tests et couverture

Le catalogue est extrait des déclarations Catch2. Les résultats proviennent des rapports JUnit de la CI du commit documenté. Un rapport absent ne constitue pas un succès.

Les tests vérifient notamment la reproduction polynomiale, l'exactitude nodale, les dérivées, les raccords, les conditions aux limites, les identités des bases, les métriques et les budgets de raffinement. Consulter les assertions pour les références et tolérances exactes.

## Reproduire les tests

```sh
ctest --test-dir <build-directory> -C Release --no-tests=error --output-on-failure --output-junit test-results.xml
```

Tester avec et sans Eigen. Consigner le compilateur, la plateforme et le commit.

## Couverture

Les mesures de couverture des lignes et des branches ne sont pas encore disponibles. Le nombre de tests réussis ne constitue pas une mesure de couverture.
