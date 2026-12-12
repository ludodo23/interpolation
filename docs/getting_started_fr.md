# Guide utilisateur

Interpolation est une bibliothèque C++14 header-only sous licence CeCILL-C. Eigen est facultatif, mais nécessaire pour Chebyshev et les ajustements B-spline/RBF.

## Installation

```sh
git clone https://github.com/ludodo23/interpolation.git
cd interpolation
conan profile detect
conan build . -o "&:with_eigen=False"
```

Inclure `interpolation.hpp` et utiliser la cible CMake `interpolation`. Pour les fonctionnalités Eigen, activer l'option Conan `with_eigen=True` et conserver une configuration cohérente entre unités de traduction.

## Premier exemple

```cpp
#include "interpolation.hpp"
#include <iostream>
int main() {
    auto x = std::make_shared<const std::vector<double>>(
        std::vector<double>{0., 1., 2.});
    auto y = std::make_shared<const std::vector<double>>(
        std::vector<double>{0., 1., 4.});
    interpolation::LinearInterpolator<double> f(x, y);
    std::cout << f.eval(1.5); // 2.5
}
```

Les abscisses doivent être finies et strictement croissantes. Les données partagées doivent rester immuables. Le mode None prolonge par une constante pour les méthodes qui le prennent en charge ; Throw rejette les requêtes hors domaine. Consulter le contrat de chaque méthode.

Le cours présente les méthodes, leurs propriétés et des exemples pratiques. La référence API décrit les paramètres et les contraintes de chaque classe.
