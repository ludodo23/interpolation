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

Ajoutez le répertoire `include/` du dépôt aux chemins d’inclusion du compilateur, puis incluez :

```cpp
#include "interpolation.hpp"
```

> Nécessite **C++14** ou une version ultérieure.

Pour un paquet CMake natif ou Conan installé, utilisez :

```cmake
find_package(interpolation CONFIG REQUIRED)
target_link_libraries(my_target PRIVATE interpolation::interpolation)
```

---

## Concepts clés

La bibliothèque est entièrement **générique** (`template <typename T>`) : elle accepte `double`, `float` ou tout type vectoriel personnalisé (Eigen, glm, etc.) satisfaisant les opérations requises par la méthode choisie : addition, soustraction, multiplication scalaire et division selon les cas. Privilégiez les types prenant en charge `T * double` et `double * T`. Les données partagées doivent rester immuables via tous leurs alias.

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

Par défaut, `ExtrapolationMode::None` prolonge les valeurs aux extrémités par des constantes. Choisissez `Linear` pour le prolongement tangent, `Polynomial` pour le prolongement du polynôme de bord ou `Throw` pour rejeter les requêtes hors domaine. Pour l’interpolation linéaire, les deux prolongements non constants coïncident :

```cpp
LinearInterpolator<double> extrapolated(x, y, ExtrapolationMode::Linear);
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
auto binary = std::make_shared<BinarySearchInterval>(x);

// Grille uniforme (nécessite un pas constant)
auto uniform = std::make_shared<UniformGridIntervalSearch>(x);

// Transmettre une stratégie à un interpolateur acceptant la recherche partagée
LinearInterpolator<double> binary_interp(y, binary);
LinearInterpolator<double> uniform_interp(y, uniform);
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

> Les exigences dépendent de la méthode. Activez le support Eigen pour utiliser les fonctionnalités optionnelles propres à Eigen.

---

## Vérifier la version

```cpp
std::cout << interpolation::version(); // version de la bibliothèque
```

---

## Gestion des erreurs

La bibliothèque lève `std::runtime_error` en cas d’entrée invalide (tailles incompatibles, abscisses non strictement croissantes, pointeurs nuls, etc.).

La macro de gestion des erreurs peut être redéfinie avant l’inclusion du fichier d’en-tête. Le gestionnaire ne doit pas retourner et la définition doit être identique dans toutes les unités de traduction :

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
