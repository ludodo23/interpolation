# Tests et couverture

Le catalogue est extrait des déclarations Catch2. Les résultats proviennent des rapports JUnit, XML détaillés Catch2 et de couverture de la CI du commit documenté. Un rapport absent ne constitue pas un succès.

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

### Convergence des splines cubiques

Sur [0,1], raffiner uniformément avec n = 8, 16, 32 intervalles. Utiliser exp(x) pour les splines clamped (dérivées imposées 1 et exp(1)) et not-a-knot, sin(pi*x) pour la spline naturelle (dérivées secondes nulles aux extrémités), et cos(2*pi*x) pour la spline périodique (valeurs et dérivées périodiques). Les valeurs nodales aux extrémités sont rendues exactement compatibles pour les deux dernières références. Mesurer l'erreur absolue maximale aux fractions 0.23, 0.51, 0.79 de chaque maille. L'ordre théorique est quatre, avec un seuil observé de 3.5 pour chaque raffinement. Ces références compatibles évitent de confondre l'effet des conditions aux limites avec l'ordre d'approximation. Les tableaux et graphiques sont produits à partir des mesures CI dans [les résultats](test_results.md).

### Convergence de Hermite tensoriel

Sur [0,1] × [0,2], prendre f(x,y) = exp(x+y/2). Les dérivées nodales mixtes exactes d'ordre (a,b) valent 2^(-b) f(x,y). Pour les degrés bicubique et biquintique, fournir respectivement les ordres 0 à 1 et 0 à 2 sur chaque axe, avec le dernier axe variant le plus rapidement dans les données nodales. Raffiner simultanément les deux axes avec n = 4, 8, 16 intervalles par axe. Les ordres théoriques sont 4 et 6, avec des seuils observés de 3.8 et 5.5.

Pour isoler l'effet de la reconstruction, répéter avec from_values, sans fournir de dérivées, pour n = 8, 16, 32. Les stencils locaux de Lagrange à trois et cinq nœuds donnent des ordres attendus de 3 et 5 pour l'interpolation, avec des seuils de 2.7 et 4.5. Dans les deux expériences, mesurer l'erreur absolue maximale sur les neuf points intérieurs par maille obtenus par le produit cartésien des fractions 0.23, 0.51, 0.79. Le paramètre de raffinement h = 1/n est normalisé : les pas physiques sont h et 2h. Les seuils sont des critères de test, non des garanties universelles. Voir les [résultats mesurés](test_results.md).

### Conditionnement des données

Sur les nœuds 0, 0.001, 0.1, 0.7, 1, perturber les valeurs de exp(x) alternativement de ±1e-6. Les poids convexes de l'interpolation linéaire imposent une amplification maximale de 1 à l'intérieur du domaine. Le test compare également la variation à la combinaison affine exacte, avec une marge absolue de 2e-15.

Pour Lagrange quadratique, utiliser les nœuds 0, h, 1 avec h = 0.1, 0.01, 0.001, 0.0001 et évaluer en q = 0.5. Les poids analytiques sont

$
\ell_0=(q-h)(q-1)/h,\quad
\ell_1=q(q-1)/(h(h-1)),\quad
\ell_2=q(q-h)/(1-h).
$

Choisir les perturbations nodales de signe égal à celui des poids et d'amplitude 1e-6. Le rapport entre variation absolue de sortie et amplitude d'entrée doit reproduire la fonction de Lebesgue locale, somme des valeurs absolues des poids, à une tolérance relative de 1e-12. Il ne s'agit ni d'un nombre de conditionnement matriciel ni du maximum global sur le domaine. Une amplification élevée est attendue lorsque les nœuds se rapprochent. Les [résultats mesurés](test_results.md) sont générés depuis les rapports CI.

### Robustesse aux changements d'échelle

En dimension un, utiliser les nœuds normalisés -1, 0, 1, 2, multipliés par s = 2^k, avec k = -500, -250, 0, 250, 500. Les valeurs nodales sont celles de f(st) = 1 + 2t. Vérifier la valeur interpolée et la dérivée normalisée s I'(st) = 2 en neuf points, avec une tolérance absolue de 1e-12. La dérivée normalisée doit être finie. Les nœuds -DBL_MAX et DBL_MAX doivent être rejetés par une exception runtime_error : leur largeur n'est pas représentable, même si les coordonnées sont finies.

En dimension deux, utiliser les axes (0, s, 2s, 3s), avec s_x = 2^k et s_y = 2^(-k), pour k = -200, -100, 0, 100, 200. Pour les interpolateurs multilinéaire et Lagrange tensoriel anisotrope de degrés (2, 3), reproduire le champ affine f(x,y) = 1 + 2x/s_x - 3y/s_y et les gradients normalisés (2, -3). Échantillonner le produit cartésien des coordonnées normalisées 0.25, 1.25, 2.75. Tolérances absolues : 1e-11 pour les valeurs et 1e-10 pour les gradients normalisés. Les échelles sont choisies pour conserver les carrés des largeurs inverses représentables. Ces essais ne garantissent pas la robustesse sur toutes les coordonnées finies.


### Protocole de régression de l'extrapolation

Les tests de régression complètent les essais scientifiques intérieurs par des références indépendantes hors domaine. À une borne e, le prolongement constant vaut f(e), avec des dérivées extérieures nulles ; le prolongement tangent vaut f(e)+(x-e)f'(e), avec une pente f'(e) et une courbure nulle. Le prolongement polynomial poursuit le polynôme de référence, tandis que Throw rejette les requêtes extérieures, y compris les dérivées. À la borne elle-même, la convention de dérivation intérieure s'applique.

| Famille | Référence et points de contrôle | Tolérance de comparaison |
|---|---|---|
| Splines quadratique et cubiques (clamped, not-a-knot) | 1+2x+3x² et 1+2x+3x²+x³ ; nœuds 0, 0.25, 1.25, 2 ; bornes et distances extérieures 0.25, 1 ; quatre modes | Marges Catch2 Approx 1e-11 pour valeurs/pentes, 1e-10 pour courbures |
| Hermite cubique et quintique | Références analytiques cubique et quintique existantes ; nœuds -1.5, -0.5, 0, 2.5 ; bornes et distances extérieures 0.125, 0.5 ; modes tangent et strict en complément des tests existants | Marge Approx 1e-10 |
| B-spline quadratique | Coefficients de Bernstein (1, 1.5, 3) sur [0,1], représentant 1+x+x² ; bornes et distances extérieures 0.25, 1 ; quatre modes | Absolue 1e-12 |
| Lagrange biquadratique | (1+x+x²)(1+y+y²) sur [0,2]² ; huit points extérieurs sur faces et coins issus de {-0.5, 0.5, 2.5}² ; valeurs, gradient et hessienne | Marge Approx 1e-10 |
| Hermite bicubique et biquintique | Même polynôme séparable sur [0,1]² ; huit points extérieurs issus de {-0.25, 0.25, 1.25}² ; neuf ordres de dérivation (a,b), de 0 à 2 par axe | Absolue 1e-10 |

Pour les méthodes tensorielles, prolonger indépendamment chaque facteur unidimensionnel, puis multiplier les dérivées analytiques correspondantes. En particulier, le prolongement tangent peut conserver des dérivées mixtes non nulles alors que les dérivées secondes pures selon les axes extérieurs s'annulent. Le mode strict doit rejeter les requêtes de dérivation extérieures testées. Les marges Catch2 Approx coexistent avec son critère relatif de comparaison ; elles ne constituent pas des bornes absolues strictes. Consulter le [catalogue des tests](test_catalogue.md) et les [résultats CI](test_results.md) pour les cas exécutés et leurs résultats.

## Couverture

Les mesures de couverture des lignes, fonctions et branches brutes/filtrées sont publiées dans les [résultats CI](test_results.md), issus de la même exécution et révision (Linux GCC Debug, C++14, sans Eigen). Le filtrage exclut les branches throw et inaccessibles. Le nombre de tests réussis ne constitue pas une mesure de couverture ; la couverture ne prouve pas la correction numérique.
