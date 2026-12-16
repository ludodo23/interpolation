# Prise en main — `interpolation.hpp`

> Une bibliothèque C++ légère d’interpolation, composée d’un seul fichier d’en-tête, par [Ludovic Andrieux](https://github.com/ludodo23).  
> Licence : CeCILL-C — utilisez `interpolation::version()` pour identifier la version installée.

---

## Installation

Cette bibliothèque est **header-only** : aucune compilation préalable n’est nécessaire. Il suffit de copier le fichier.

```bash
# Cloner le dépôt
git clone https://github.com/ludodo23/interpolation.git
```

Puis incluez-le dans votre projet :

```cpp
#include "interpolation/include/interpolation.hpp"
```

> Nécessite **C++14** ou une version ultérieure.

Pour un paquet CMake natif ou Conan installé, utilisez :

```cmake
find_package(interpolation CONFIG REQUIRED)
target_link_libraries(my_target PRIVATE interpolation::interpolation)
```

La prise en charge d’Eigen est facultative ; le paquet doit être configuré avec Eigen activé pour les fonctionnalités de la bibliothèque qui en dépendent.

---

## Concepts clés

La bibliothèque est entièrement **générique** (`template <typename T>`) : elle accepte `double`, `float` ou tout type vectoriel personnalisé (Eigen, glm, etc.) satisfaisant les exigences arithmétiques et de construction de l’interpolateur choisi. Pour des types portables, fournissez la copie, l’affectation, l’addition, la soustraction, les deux ordres de multiplication scalaire et la division scalaire si nécessaire.

---

## Interpolation linéaire

```cpp
#include "interpolation.hpp"
using namespace interpolation;

auto x = std::make_shared<const std::vector<double>>(std::vector<double>{0.0, 1.0, 2.0, 3.0});
auto y = std::make_shared<const std::vector<double>>(std::vector<double>{0.0, 1.0, 4.0, 9.0});

LinearInterpolator<double> interp(x, y);

double val = interp.eval(1.5); // ≈ 2.5
```

Évaluation sur un ensemble de points :

```cpp
std::vector<double> xs = {0.5, 1.5, 2.5};
auto ys = interp.eval_batch(xs);
```

Par défaut, les valeurs sont **bornées** au domaine des données. Pour activer l’extrapolation :

```cpp
LinearInterpolator<double> interp(x, y, ExtrapolationMode::Polynomial);
```

---

## Spline de Catmull-Rom

Produit une courbe lisse **sans fournir les dérivées** : les pentes sont estimées automatiquement à partir des points voisins.

```cpp
CatmullRomInterpolator<double> spline(x, y);

double val = spline.eval(1.5);
```

---

## Spline d’Hermite cubique

À utiliser lorsque la **dérivée exacte à chaque nœud** est connue :

```cpp
auto slopes = std::make_shared<const std::vector<double>>(
    std::vector<double>{0.0, 2.0, 4.0, 6.0} // dy/dx à chaque nœud
);

CubicHermiteInterpolator<double> hermite(x, y, slopes);

double val = hermite.eval(1.5);
```

---

## Stratégies de recherche d’intervalle

La stratégie par défaut est `LinearCachedIntervalSearch`, efficace pour les requêtes séquentielles (monotones). Elle peut être remplacée :

| Stratégie | Usage recommandé |
|---|---|
| `LinearCachedIntervalSearch` | Requêtes séquentielles / monotones (par défaut) |
| `BinarySearchInterval` | Accès aléatoire, usage général |
| `UniformGridIntervalSearch` | Données uniformément espacées — O(1) nominal, repli dichotomique |

```cpp
// Recherche dichotomique
auto search = std::make_shared<BinarySearchInterval>(x);

// Autre possibilité, pour une grille uniforme :
// auto search = std::make_shared<UniformGridIntervalSearch>(x);

// Transmettre la stratégie à un interpolateur
LinearInterpolator<double> interp(y, search);
```

---

## Types personnalisés (par exemple Eigen)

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

> Les résultats arithmétiques doivent être convertibles en `T` ; la multiplication par zéro doit préserver la forme de la valeur.

---

## Vérifier la version

```cpp
std::cout << interpolation::version(); // version de la bibliothèque
```

---

## Gestion des erreurs

La bibliothèque lève `std::runtime_error` en cas d’entrée invalide (tailles incompatibles, abscisses non strictement croissantes, pointeurs nuls, etc.).

La macro de gestion des erreurs peut être redéfinie avant l’inclusion du fichier d’en-tête. Le gestionnaire ne doit pas retourner (il doit lever une exception ou terminer le programme) :

```cpp
#define INTERP_ERROR(msg) myCustomHandler(msg)
#include "interpolation.hpp"
```

---

## Référence rapide

| Classe | Description |
|---|---|
| `LinearInterpolator<T>` | Interpolation linéaire par morceaux |
| `CatmullRomInterpolator<T>` | Spline lisse, pentes estimées automatiquement |
| `CubicHermiteInterpolator<T>` | Spline lisse, pentes fournies par l’utilisateur |
| `BinarySearchInterval` | Recherche d’intervalle à usage général |
| `LinearCachedIntervalSearch` | Rapide pour les requêtes séquentielles (par défaut) |
| `UniformGridIntervalSearch` | O(1) nominal pour les grilles uniformes, avec repli dichotomique |
