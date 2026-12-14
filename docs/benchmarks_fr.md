# Performances

Aucune mesure de performance contrôlée n'est encore disponible pour ce commit. Les durées des tests unitaires ne sont pas des benchmarks.

Les futurs rapports distingueront construction et évaluation et préciseront matériel, compilateur, options, configuration Eigen, taille des données, répétitions, médiane, dispersion, mémoire et erreur numérique. Les études de passage à l'échelle utiliseront les mêmes entrées et objectifs de précision.


## Profilage Tracy

Configurer une compilation Release distincte avec Conan :

```bash
conan install . --build=missing -s build_type=Release -o "&:tracy=True"
cmake --preset conan-release
cmake --build --preset conan-release
ctest --preset conan-release -R profile_interpolation_smoke -V
```

Pour une capture interactive, démarrer un profileur Tracy 0.15.0 compatible et lancer l'exécutable profile_interpolation depuis le répertoire de compilation. Se connecter pendant son exécution ; la charge courte du test peut se terminer avant la connexion. Les zones nommées distinguent construction, trois stratégies de recherche, évaluation scalaire et par lots. Le test vérifie une référence affine sans connexion au profileur. Le surcoût du profilage et les durées du test ne constituent pas des mesures de performance contrôlées.

Les zones internes sont activées par `INTERPOLATION_ENABLE_TRACY=1` dans les deux exécutables de développement. Les consommateurs ordinaires n'ont besoin ni de Tracy ni de ses headers. En cas d'activation manuelle, lier TracyClient et utiliser les mêmes définitions de profilage dans toutes les unités de compilation du programme pour respecter l'ODR. Les zones fines ajoutent un surcoût ; désactiver Tracy pour les mesures de référence.
