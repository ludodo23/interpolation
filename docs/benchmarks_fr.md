# Performances

Les durées des tests unitaires ne sont pas des benchmarks. La section des résultats mesurés, lorsqu'elle est disponible, est générée à partir des données CI de la même révision.

## Protocole de recherche d'intervalle et d'évaluation par lots

La charge Tracy sert au contrôle de bon fonctionnement et au profilage, pas à établir une référence chronométrique. Mesurer séparément en Release sans instrumentation.

- La recherche binaire utilise upper_bound (complexité logarithmique) ; la recherche avec cache parcourt les intervalles depuis un indice atomique (pire cas linéaire, favorable à la localité) ; la recherche uniforme valide les espacements à la construction puis utilise un calcul arithmétique avec repli binaire si les arrondis empêchent un encadrement valide.
- Utiliser des nœuds uniformes dyadiques exactement représentables sur [0,1] et des nœuds non uniformes strictement croissants sur le même domaine. Ne pas construire la stratégie uniforme sur une grille non uniforme.
- Comparer les mêmes requêtes dans les ordres croissant, décroissant et mélangé de façon déterministe. Vérifier les nœuds exacts, les bornes, les intervalles par une référence indépendante et les évaluations linéaires par une fonction affine analytique.
- Séparer construction et évaluation. Allouer entrées et sorties hors chronométrage de l'évaluation. Comparer les évaluations scalaires et par lots avec des tampons préalloués de même taille.
- Faire varier indépendamment le nombre de nœuds et de requêtes. Effectuer un échauffement, chronométrer avec une horloge monotone, publier médiane et dispersion en ns/requête (ns/objet pour la construction). Vérifier les sorties hors chronométrage.
- Enregistrer révision, matériel, système, compilateur, configuration de compilation, Eigen et paramètres de charge. Ne pas imposer de seuil temporel sur les runners partagés. Publier les résultats mesurés sans généraliser les performances de la charge affine scalaire.

### Reproduire les mesures

```bash
conan install . --build=missing -s build_type=Release -s compiler.cppstd=14
cmake --preset conan-release
cmake --build --preset conan-release --target benchmark_interpolation
ctest --preset conan-release -R benchmark_interpolation_smoke -V
```

Lancer benchmark_interpolation depuis son répertoire de compilation et rediriger la sortie standard vers benchmarks.csv. L'exécution complète utilise 65, 1025 et 4097 nœuds, 1025 et 16385 requêtes, la graine 19001, un échauffement et neuf répétitions chronométrées. La recherche avec cache conserve son état entre les séquences répétées, y compris le retour de la dernière à la première requête. La construction mesure les objets de recherche (32 par répétition), allocation et validation comprises, mais exclut leur destruction et la construction de l'interpolateur. La consommation mémoire n'est pas mesurée ; la précision numérique est vérifiée avec une tolérance absolue de 1e-12, sans publier de distribution des erreurs.

## Profilage Tracy

Configurer une compilation Release distincte avec Conan :

```bash
conan install . --build=missing -s build_type=Release -o "&:tracy=True"
cmake --preset conan-release
cmake --build --preset conan-release
ctest --preset conan-release -R profile_interpolation_smoke -V
```

Pour une capture interactive, démarrer un profileur Tracy 0.15.0 compatible et lancer l'exécutable profile_interpolation depuis le répertoire de compilation. Utiliser les options ci-dessous pour attendre la connexion et prolonger la capture. Les zones nommées distinguent construction, trois stratégies de recherche, évaluation scalaire et par lots. Le test vérifie une référence affine sans connexion au profileur. Le surcoût du profilage et les durées du test ne constituent pas des mesures de performance contrôlées.

Les zones internes sont activées par `INTERPOLATION_ENABLE_TRACY=1` dans les deux exécutables de développement. Les consommateurs ordinaires n'ont besoin ni de Tracy ni de ses headers. En cas d'activation manuelle, lier TracyClient et utiliser les mêmes définitions de profilage dans toutes les unités de compilation du programme pour respecter l'ODR. Les zones fines ajoutent un surcoût ; désactiver Tracy pour les mesures de référence.

Depuis le répertoire contenant l'exécutable :

```bash
./profile_interpolation --wait-for-profiler --duration 30
./profile_interpolation --wait-for-profiler --iterations 1000
```

Sans argument, une seule charge est exécutée sans attendre. La durée (1 à 86400 secondes) commence après la connexion si demandée. Les limites combinées arrêtent la charge à la première limite atteinte, à la fin d'une itération. L'attente de connexion est volontairement sans limite ; Ctrl+C permet de l'interrompre.
