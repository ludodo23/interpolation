# Tests et couverture

Le catalogue est extrait des déclarations Catch2. Les résultats proviennent des rapports JUnit de la CI du commit documenté. Un rapport absent ne constitue pas un succès.

Les tests vérifient notamment la reproduction polynomiale, l'exactitude nodale, les dérivées, les raccords, les conditions aux limites, les identités des bases, les métriques et les budgets de raffinement. Consulter les assertions pour les références et tolérances exactes.

## Reproduire les tests

```sh
ctest --test-dir <build-directory> -C Release --no-tests=error --output-on-failure --output-junit test-results.xml
```

Tester avec et sans Eigen. Consigner le compilateur, la plateforme et le commit.


## Protocoles scientifiques

Les vérifications suivantes utilisent des références analytiques indépendantes, et non un autre appel à l'interpolateur. Les tolérances absolues concernent les domaines indiqués et les scalaires double précision ; elles ne constituent pas des bornes universelles.

| Famille | Référence et propriété | Tolérance absolue |
|---|---|---|
| Méthodes locales 1D | Polynômes affine, quadratique et cubique sur nœuds irréguliers dans [-1, 2] ; valeurs et dérivées disponibles | Valeurs 1e-12 ; première 1e-11 ; seconde 1e-10 |
| Splines | Cubique à bords imposés/not-a-knot, quadratique à pente prescrite ; courbure naturelle et raccord périodique | Valeurs 1e-11 ; première 1e-10 ; seconde 1e-9 |
| B-splines | Monômes de Bernstein x³ et x²y³ sur domaines unitaires ; dérivées analytiques | Valeurs 1e-12 ; première 1e-11 ; seconde 1e-10 |
| Lagrange tensoriel | (1+x²)(2+y³) sur axes irréguliers ; dérivées pures et mixtes | Valeurs 1e-10 ; première 1e-9 ; seconde 1e-8 |
| Simplexes | Quadratique non séparable sur triangle oblique ; champ affine sur triangles adjacents et simplexes rectilignes | Respectivement 1e-10 et 1e-11 |
| IDW | Moyenne pondérée indépendante en long double, poids inverse du carré de la distance ; bornes et exactitude nodale | 1e-12 hors nœuds |
| RBF | Reproduction affine avec augmentation polynomiale (Eigen) | 1e-10 |
| Grilles creuses | Champ affine sur [-2,3] × [1,7], grilles fixes et adaptatives | 1e-10 |

### Protocole de convergence

Pour f(x)=exp(x) sur [0,1], utiliser des maillages uniformes de 4, 8 et 16 intervalles. Échantillonner chaque intervalle aux positions relatives 0,23, 0,51 et 0,79. L'erreur E est le maximum absolu sur ces 3n points, et non un supremum certifié. Hermite reçoit les dérivées analytiques exactes.

L'ordre observé est log2(E(n)/E(2n)). Les ordres attendus sont respectivement 2, 3, 4 et 6 pour les méthodes linéaire, quadratique, Hermite cubique et Hermite quintique ; les seuils sont 1,8, 2,7, 3,8 et 5,5. Ils tiennent compte des effets de maillage fini et des arrondis. Voir les [résultats mesurés](test_results.md) pour les tableaux et graphiques associés à la révision.

Pour reproduire le XML détaillé, exécuter le binaire de tests compilé :

```sh
test_interpolation "[scientific]" --reporter xml --success --out scientific-results.xml
```

Ces protocoles constituent un sous-ensemble des tests ; consulter les sources pour les cas supplémentaires et les tolérances exactes des assertions.

## Couverture

Les mesures de couverture des lignes et des branches ne sont pas encore disponibles. Le nombre de tests réussis ne constitue pas une mesure de couverture.
