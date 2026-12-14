# Interpolation — théorie et pratique C++

[English version](INTERPOLATORS.en.md) · [Référence API](api_reference.rst)

## Parcours pédagogique

Ce cours présente les méthodes locales, les constructions globales, les données irrégulières et les approximations en grande dimension. Les exemples utilisent le véritable en-tête public de la bibliothèque.

Interpoler consiste à construire S tel que S(x_i)=y_i. Approcher consiste à minimiser un écart, éventuellement avec régularisation. Une erreur nulle aux nœuds ne garantit pas une bonne précision entre eux. Il faut distinguer erreur de mesure, erreur de modèle et erreur d'arrondi.

Pour une fonction suffisamment dérivable, le reste de Lagrange de degré p vaut $f^{(p+1)}(\xi)\prod_i(x-x_i)/(p+1)!$. La réduction du pas améliore donc la précision sous des hypothèses de régularité. Pour l'interpolation linéaire, l'erreur maximale sur une cellule de largeur h est bornée par $h^2\max|f''|/8$. Pour Hermite cubique avec pentes exactes, le reste vaut $f^{(4)}(\xi)(x-a)^2(x-b)^2/24$. Augmenter le degré ne suffit pas si les données sont bruitées ou les nœuds mal conditionnés.

## Architecture et installation

La bibliothèque est header-only C++14, dans include/interpolation.hpp. Les classes publiques gèrent les valeurs, les objets de core mutualisent géométrie, recherche, bases et noyaux numériques. Eigen est facultatif : Chebyshev et les ajustements B-spline/RBF l'utilisent, mais les méthodes polynomiales, les simplexes, IDW et les grilles creuses n'en ont pas besoin.

```sh
conan profile detect
conan build . -o "&:with_eigen=False"
conan build . -o "&:with_eigen=True"
```

Avec CMake, lier la cible INTERFACE interpolation. INTERPOLATION_WITH_EIGEN active les API correspondantes. Ne pas mélanger les configurations de macros entre unités de traduction. Les valeurs génériques doivent permettre l'addition et la multiplication par un scalaire; certaines API historiques imposent des opérations supplémentaires.

### Contrats de l'API publique

L'API stable comprend les interpolateurs, alias, stratégies de recherche, énumérations et fonctions utilitaires publics documentés dans `interpolation`. Les détails de `interpolation::core` ne sont pas indépendamment stables, même lorsqu'ils sont exposés par des alias publics. La politique de compatibilité 1.0 préserve les signatures et comportements documentés au sein de la version majeure ; les corrections peuvent rectifier des résultats erronés. Les surcharges historiques booléennes restent prises en charge (true = Polynomial, false = None).

Les vecteurs partagés de nœuds et de valeurs doivent rester immuables par tous leurs alias pendant la durée de vie de l'interpolateur. Ne pas réaffecter une stratégie de recherche tant qu'un interpolateur la conserve. Les références empruntées exigent que le stockage sous-jacent reste vivant. Les évaluations constantes concurrentes exigent des données immuables, des opérations sur les valeurs et une stratégie de recherche compatibles avec la concurrence ; aucune affectation ni destruction ne doit chevaucher une évaluation.

Les évaluations par lots via pointeurs exigent une taille non négative et des plages d'entrée et de sortie valides d'au moins cette taille, sans recouvrement destructeur. Les lots vides acceptent les pointeurs nuls ; les lots non vides les rejettent. Les éléments de sortie doivent déjà exister. Une exception peut laisser une sortie partiellement écrite. Pour des valeurs vectorielles génériques portables, fournir l'addition, la soustraction et les deux conventions de multiplication scalaire (`T * double` et `double * T`), avec des résultats équivalents. Fournir la division par un double lorsqu'elle est requise. Chaque algorithme peut accepter un ensemble réduit d'opérations ; les types existants ne proposant que la multiplication à droite restent compatibles lorsque celle-ci suffit. Certaines méthodes exigent aussi une construction ou un accès aux composantes. La construction par défaut n'est pas universellement garantie.

Utiliser des configurations INTERPOLATION_WITH_EIGEN, INTERPOLATION_ENABLE_TRACY, TRACY_ENABLE et INTERP_ERROR identiques entre unités de traduction. Une personnalisation d'INTERP_ERROR ne doit pas rendre la main. Par défaut, les violations détectées des contrats lèvent std::runtime_error ; les allocations et opérations utilisateur peuvent lever d'autres exceptions.

Les interpolateurs linéaire et Catmull-Rom exposent les dérivées premières analytiques et secondes par morceaux. Aux nœuds intérieurs, les stratégies intégrées sélectionnent l'intervalle droit ; au dernier nœud, le dernier intervalle. Cette convention unilatérale ne garantit pas la dérivabilité. Hors domaine, None prolonge constamment, Linear utilise les pentes aux extrémités, Polynomial prolonge le polynôme de bord et Throw rejette la requête. Les prolongements tensoriels agissent axe par axe ; Linear et Polynomial coïncident pour le multilinéaire. Les maillages simpliciaux linéaires rejettent None ; ceux d'ordre supérieur acceptent seulement Throw et Polynomial. La sélection du simplexe rectilinéaire utilise les fractions locales, y compris hors domaine. Pour les grilles creuses, Linear et Polynomial évaluent tous deux la base hiérarchique hors domaine. IDW et RBF n'ont pas de paramètre de mode d'extrapolation.

| Données | Méthode de départ | Pourquoi |
|---|---|---|
| Série bruitée ordonnée | Linéaire | Pas de dépassement dans la cellule |
| Trajectoire avec vitesses | Hermite cubique | Dérivée cohérente |
| Trajectoire avec accélérations | Hermite quintique | Continuité C2 |
| Table 1D lisse sans pentes | Spline cubique | Continuité globale C2 |
| Éphéméride compacte | Chebyshev par morceaux | Approximation spectrale |
| Champ rectiligne | Multilinéaire | Poids convexes |
| Champ avec dérivées | Hermite tensoriel | Traces partagées lisses |
| Maillage irrégulier | Simplexes | Connectivité explicite |
| Mesures dispersées | IDW ou RBF | Pas de grille imposée |
| Fonction de grande dimension | Grille creuse | Économie de points sous régularité mixte |

## Interpolation unidimensionnelle

![Courbes et bases 1D](figures/one-dimensional.svg)

Soient des abscisses strictement croissantes x_i, les valeurs y_i, h=x_(i+1)-x_i et t=(x-x_i)/h. La recherche d'intervalle est séparée de l'évaluation : BinarySearchInterval coûte O(log M), UniformGridIntervalSearch O(1) sur grille validée, LinearCachedIntervalSearch exploite la proximité des requêtes mais peut parcourir O(M) intervalles. Les dérivées aux nœuds suivent la convention de cellule droite, sauf au dernier nœud.

(course-fr-linear)=
### Linéaire

{ref}`English version <course-en-linear>` · {ref}`API C++ <api-fr-family-linear>`

$$
P=(1-t)y_i+ty_{i+1}.
$$

Deux valeurs suffisent. La pente est (y_(i+1)-y_i)/h, la dérivée seconde est nulle dans la cellule. La fonction est C0, pas nécessairement C1. Les poids positifs de somme un préservent les bornes scalaires. LinearInterpolator<T> convient aux tables robustes.

(course-fr-quadratic)=
### Quadratique de Lagrange

{ref}`English version <course-en-quadratic>` · {ref}`API C++ <api-fr-family-quadratic>`

$$
P_2(x)=\sum_{j=0}^2 y_j L_j(x),\quad L_j(x)=\prod_{k\ne j}\frac{x-x_k}{x_j-x_k}.
$$

Chaque base vaut un à son nœud et zéro aux autres. QuadraticInterpolator<T> utilise trois nœuds, non uniformes possibles, avec stencil commençant à max(0,i-1). La différentiation de la base donne les deux premières dérivées. Le noyau core::lagrange_weights normalise les coordonnées et calcule les dérivées par récurrence de produits. Reproduction exacte des quadratiques, continuité C0, dépassements possibles. Aux limites, le stencil est unilatéral.

(course-fr-cubic-hermite)=
### Hermite cubique

{ref}`English version <course-en-cubic-hermite>` · {ref}`API C++ <api-fr-family-cubic-hermite>`

$$
P(t)=(2t^3-3t^2+1)y_i+(t^3-2t^2+t)hm_i+(-2t^3+3t^2)y_{i+1}+(t^3-t^2)hm_{i+1}.
$$

Les quatre contraintes sont deux valeurs et deux pentes physiques. Les facteurs h sont indispensables : d/dx=(1/h)d/dt. CubicHermiteInterpolator<T> reproduit les cubiques si les pentes sont exactes. Les pentes partagées assurent C1; aucune monotonie générale n'est garantie.

(course-fr-catmull-rom)=
### Catmull–Rom

{ref}`English version <course-en-catmull-rom>` · {ref}`API C++ <api-fr-family-catmull-rom>`

CatmullRomInterpolator<T> estime les pentes à partir des valeurs voisines avant d'appliquer Hermite cubique. Sur grille uniforme, la pente intérieure classique est (y_(i+1)-y_(i-1))/(2h). Les règles non uniformes et d'extrémité dépendent de l'implémentation. Quatre échantillons typiques, continuité C1 avec pentes partagées, pas de reproduction cubique générale.

(course-fr-quintic-hermite)=
### Hermite quintique

{ref}`English version <course-en-quintic-hermite>` · {ref}`API C++ <api-fr-family-quintic-hermite>`

QuinticHermiteInterpolator<T> impose valeur, pente et courbure aux deux extrémités. Pour P(t)=sum a_k t^k, a_0=y_i, a_1=hm_i, a_2=h²s_i/2; les trois coefficients restants satisfont les contraintes à t=1. Les six degrés de liberté donnent une reproduction quintique avec dérivées exactes et C2 avec données partagées. Application : position, vitesse, accélération d'une trajectoire.

(course-fr-chebyshev)=
### Chebyshev par morceaux

{ref}`English version <course-en-chebyshev>` · {ref}`API C++ <api-fr-family-chebyshev>`

$$
P(x)=\sum_{k=0}^p c_k T_k(u),\quad u=2(x-a)/(b-a)-1.
$$

T_0=1, T_1=u, T_(k+1)=2uT_k-T_(k-1). Les coefficients ne sont pas divisés par deux. Clenshaw évalue la série en O(p) sans construire toutes les puissances. Les nœuds de Lobatto cos(jπ/p) réduisent les oscillations de bord. PiecewiseChebyshevInterpolator<T> est disponible avec Eigen; les dérivées sont mises à l'échelle physique. Des ajustements indépendants ne garantissent pas la continuité entre segments. Les sondes d'erreur adaptatives ne constituent pas une borne rigoureuse.

## Grilles rectilignes et produits tensoriels

![Stencils tensoriels](figures/tensor-stencils.svg)

core::RectilinearGrid<N> possède les axes, dimensions et strides. Les axes sont croissants, non uniformes autorisés. Le dernier axe varie le plus vite : en 3D, offset=(i*n_y+j)*n_z+k. La recherche renvoie cellule, fractions, largeurs et offset; la contraction tensorielle combine les valeurs sans imposer Eigen.

(course-fr-multilinear)=
### Multilinéaire

{ref}`English version <course-en-multilinear>` · {ref}`API C++ <api-fr-family-multilinear>`

$$
P(\mathbf x)=\sum_{\epsilon\in\{0,1\}^N} f_\epsilon\prod_d t_d^{\epsilon_d}(1-t_d)^{1-\epsilon_d}.
$$

MultilinearInterpolator<T,N>, BilinearInterpolator<T>, TrilinearInterpolator<T> utilisent 2^N sommets. Reproduction des fonctions affines par axe, y compris xy et xyz. C0, gradients généralement discontinus aux faces. Les poids sont convexes à l'intérieur. eval, derivative(point,axis), gradient et eval_batch sont disponibles. Coût O(2^N) hors recherche, gradient O(N 2^N).

(course-fr-tensor-lagrange)=
### Lagrange tensoriel

{ref}`English version <course-en-tensor-lagrange>` · {ref}`API C++ <api-fr-family-tensor-lagrange>`

$$
P(\mathbf x)=\sum_{j_1,\ldots,j_N}f_{j_1,\ldots,j_N}\prod_d L_{d,j_d}(x_d).
$$

TensorLagrangeInterpolator<T,N,P> impose un degré uniforme; AnisotropicTensorLagrangeInterpolator<T,P0,P1,...> accepte des degrés distincts. Le stencil par axe commence à clamp(i-floor((P-1)/2),0,M-P-1). BiquadraticInterpolator, BicubicLagrangeInterpolator, TriquadraticInterpolator et TricubicInterpolator sont des alias. La convention quadratique peut différer de la classe 1D dédiée. Les dérivées partielles remplacent les poids de l'axe concerné par leurs dérivées; partial accepte les ordres 0–2 par axe. Les dérivées mixtes sont disponibles.

| Degré | 1D | 2D | 3D | 4D |
|---|---:|---:|---:|---:|
| 1 | 2 | 4 | 8 | 16 |
| 2 | 3 | 9 | 27 | 81 |
| 3 | 4 | 16 | 64 | 256 |
| 4 | 5 | 25 | 125 | 625 |
| 5 | 6 | 36 | 216 | 1296 |

Reproduction exacte du degré par axe, C0 pour traces compatibles, pas de C1 général. Coût de préparation O(sum(P_d+1)^2), contraction O(product(P_d+1)). Les degrés élevés et nœuds rapprochés dégradent le conditionnement.

(course-fr-tensor-hermite)=
### Hermite tensoriel

{ref}`English version <course-en-tensor-hermite>` · {ref}`API C++ <api-fr-family-tensor-hermite>`

TensorHermiteInterpolator<T,N,R> utilise R=1 pour cubique, R=2 pour quintique. Les données par nœud sont les dérivées multi-indices de 0 à R par axe, dernier axe rapide. En bicubique : f, fy, fx, fxy. Chaque dérivée physique est multipliée par le produit des h_d élevés à son ordre. Les 4^N ou 6^N degrés de liberté donnent C1 ou C2 avec données partagées cohérentes. from_values estime les dérivées par Lagrange local sur 3 ou 5 nœuds par axe, puis compose les dérivations pour les termes mixtes. Cela ne garantit pas la reproduction exacte de tous les polynômes cubiques ou quintiques. Les alias BicubicHermiteInterpolator, TricubicHermiteInterpolator, BiquinticHermiteInterpolator, TriquinticHermiteInterpolator sont disponibles.

(course-fr-simplex)=
## Simplexes

{ref}`English version <course-en-simplex>` · {ref}`API C++ <api-fr-family-simplex>`

![Nœuds triangulaires et tétraédriques](figures/simplex-stencils.svg)

Un simplexe N-D comporte N+1 sommets affinement indépendants. Les coordonnées barycentriques satisfont x=sum lambda_i v_i et sum lambda_i=1. À l'intérieur, toutes sont positives ou nulles. core::BarycentricMap<N> calcule une inverse affine mise à l'échelle avec pivotement et rejette les cellules numériquement dégénérées.

SimplexInterpolator<T,N> reçoit sommets, connectivité et valeurs. La recherche parcourt les cellules, choisit la première contenant le point à une tolérance près. Coût de construction O(C N³), recherche O(C N²). La conformité et l'absence de recouvrement sont des préconditions. Les alias TriangularMeshInterpolator et TetrahedralMeshInterpolator facilitent l'usage. La combinaison P=sum lambda_i f_i reproduit les fonctions affines; gradient constant par cellule.

RectilinearSimplexInterpolator<T,N> applique la subdivision de Freudenthal : trier les fractions normalisées décroissantes, partir du sommet inférieur puis avancer selon les axes triés. Les poids sont 1-t_max, différences successives et t_min. TetrahedralInterpolator<T> est l'alias 3D. On utilise N+1 valeurs au lieu de 2^N, au prix de la perte de reproduction des termes croisés comme xy.

### Simplexes d'ordre supérieur

$$
L_\alpha(\lambda)=\prod_{i=0}^N\prod_{j=0}^{\alpha_i-1}\frac{p\lambda_i-j}{\alpha_i-j},\quad \sum_i\alpha_i=p.
$$

core::SimplexLagrangeBasis énumère les compositions de p et calcule poids et dérivées par produits. SimplexLagrangeInterpolator<T,N,P> sépare géométrie affine et connectivité nodale. Le nombre de nœuds est binomial(N+p,p), espace de degré total p, contrairement au produit tensoriel.

| Degré | Segment | Triangle | Tétraèdre | Simplexe 4D |
|---|---:|---:|---:|---:|
| 1 | 2 | 3 | 4 | 5 |
| 2 | 3 | 6 | 10 | 15 |
| 3 | 4 | 10 | 20 | 35 |
| 4 | 5 | 15 | 35 | 70 |
| 5 | 6 | 21 | 56 | 126 |

Alias QuadraticTriangleInterpolator, CubicTriangleInterpolator, QuadraticTetrahedralInterpolator, CubicTetrahedralInterpolator. C0 si les nœuds de face sont cohérents. Géométrie courbe non prise en charge. Throw et Polynomial seulement pour les simplexes supérieurs; le maillage linéaire explicite accepte aussi Linear, mais pas None. Hors maillage, la cellule de plus faible masse barycentrique négative est sélectionnée, ce qui n'est pas une projection euclidienne.

## Splines

(course-fr-splines)=
### Splines quadratiques et cubiques

{ref}`English version <course-en-splines>` · {ref}`API C++ <api-fr-family-splines>`

Une spline est un polynôme par morceaux soumis à des contraintes de raccordement. QuadraticSplineInterpolator<T> impose une pente initiale, propage la pente de cellule en cellule et assure C1. CubicSplineInterpolator<T> assure C2. Soit M_i=S''(x_i), delta_i=(y_(i+1)-y_i)/h_i. La continuité de S' impose :

$$
h_{i-1}M_{i-1}+2(h_{i-1}+h_i)M_i+h_iM_{i+1}=6(\delta_i-\delta_{i-1}).
$$

Deux conditions de bord ferment le système : Natural (courbure nulle), Clamped (pentes imposées), NotAKnot (continuité de la dérivée troisième aux premiers et derniers nœuds intérieurs), Periodic (raccord des dérivées et valeurs compatibles). Les valeurs périodiques aux extrémités doivent être identiques, précondition du code. Periodic ne signifie pas repliement automatique des requêtes. Le solveur de Thomas et la correction cyclique construisent les coefficients en O(M), puis la recherche binaire coûte O(log M). La spline naturelle ne reproduit pas tout cubique.

(course-fr-bsplines)=
### B-splines

{ref}`English version <course-en-bsplines>` · {ref}`API C++ <api-fr-family-bsplines>`

Pour un vecteur de nœuds non décroissant U, la base de degré zéro est l'indicatrice de [U_i,U_(i+1)). La récurrence de Cox-de Boor est :

$$
B_{i,p}=\frac{x-U_i}{U_{i+p}-U_i}B_{i,p-1}+\frac{U_{i+p+1}-x}{U_{i+p+1}-U_{i+1}}B_{i+1,p-1}.
$$

Les termes de dénominateur nul sont nuls. Le domaine est [U_p,U_n], n nombre de coefficients. Le dernier point prend la limite gauche. core::BSplineBasis fournit les poids locaux et leurs deux premières dérivées. BSplineInterpolator<T> calcule S=sum c_i B_i; eval_de_boor applique des mélanges successifs de coefficients en O(p²). Les coefficients ne sont pas les valeurs échantillonnées. Les bases positives forment une partition de l'unité; multiplicité intérieure m donne C^(p-m) pour m<=p, discontinuité possible pour m=p+1.

TensorBSplineInterpolator<T,N> accepte des degrés par axe, coefficients dernier axe rapide, dérivées partielles et mixtes. Avec Eigen, fit_bspline et fit_tensor_bspline<N> ajustent les données scalaires par QR pivoté avec rejet du rang déficient. Le tensoriel résout successivement par axe plutôt que de former une matrice de Kronecker. Nœuds explicites requis; pas de choix automatique ni de lissage pénalisé.

## Données dispersées

![Nuages de points et grilles creuses](figures/scattered-sparse.svg)

core::ScatteredPointCloud<N> possède les coordonnées finies distinctes et les échelles positives. La distance est la norme euclidienne des différences divisées par les échelles. Les doublons sont rejetés. La recherche parcourt les points et trie les voisins, avec égalités départagées par indice d'origine.

(course-fr-idw)=
### Shepard / IDW

{ref}`English version <course-en-idw>` · {ref}`API C++ <api-fr-family-idw>`

$$
P(x)=\frac{\sum_i w_i y_i}{\sum_i w_i},\quad w_i=(d_{min}/d_i)^q.
$$

IDWInterpolator<T,N> (alias ShepardInterpolator) retourne directement la valeur si la distance est nulle. Les poids relatifs évitent le débordement près d'un échantillon. Options : power=2, neighbors=0 (tous), radius=infini. Les poids convexes préservent les bornes scalaires et reproduisent les constantes, pas généralement les fonctions affines. Hors enveloppe convexe autorisé; voisinage vide rejeté. Les coupures dures de voisinage peuvent introduire des discontinuités. Pas de KD-tree ni de dérivées.

(course-fr-rbf)=
### RBF

{ref}`English version <course-en-rbf>` · {ref}`API C++ <api-fr-family-rbf>`

$$
P(x)=\sum_i w_i\phi(\|x-x_i\|)+q(x).
$$

RBFInterpolator<T,N> propose Gaussian exp(-t²), Multiquadric négatif -sqrt(1+t²), InverseMultiquadric 1/sqrt(1+t²), ThinPlateSpline r² log(r), Polyharmonic d'ordre 1 à 5 et WendlandC2 (1-t)^4(1+4t) pour t<1. t=epsilon*r. Wendland C2 est limité aux dimensions 1 à 3. Les polyharmoniques d'ordres 1,4,5 utilisent un signe négatif, les autres positif; ThinPlateSpline et Polyharmonic ignorent epsilon.

$$
\begin{bmatrix}K+\lambda I&P\\P^T&0\end{bmatrix}\begin{bmatrix}w\\c\end{bmatrix}=\begin{bmatrix}y\\0\end{bmatrix}.
$$

Les contraintes P^T w=0 et l'augmentation polynomiale (degré total jusqu'à 2) assurent la formulation des noyaux conditionnellement positifs. Les monômes utilisent les coordonnées mises à l'échelle relativement au premier point. fit avec Eigen construit la matrice dense, effectue QR pivoté et rejette le rang déficient. Pour les valeurs génériques, un opérateur de résolution scalaire est appliqué aux échantillons. Coût O(M³), mémoire O(M²), évaluation O(MN). Sans régularisation et avec système non singulier, reproduction nodale; lambda>0 donne une approximation. Les coefficients sont accessibles et évaluables sans Eigen. Pas de solveur creux, sélection automatique de forme ou estimation du conditionnement.

(course-fr-sparse-grid)=
## Grilles creuses

{ref}`English version <course-en-sparse-grid>` · {ref}`API C++ <api-fr-family-sparse-grid>`

Les grilles tensorielles souffrent de la malédiction de la dimension. Pour des opérateurs 1D emboîtés U_l, les différences hiérarchiques Delta_l=U_l-U_(l-1), avec U_(-1)=0, permettent de construire :

$$
A_L=\sum_{\sum_d a_d\ell_d\le L}\bigotimes_d\Delta_{\ell_d}.
$$

core::SparseGrid<N> utilise les extrémités au niveau zéro, puis les multiples impairs de 2^-l. Les coûts entiers a_d définissent l'anisotropie. Les nœuds sont ordonnés par niveau pondéré puis par indices. SparseGridInterpolator<T,N> calcule chaque surplus comme la différence entre la valeur échantillonnée et l'interpolant précédent. Les bases chapeau tensorielles valent un au nouveau nœud et zéro aux anciens. from_function échantillonne une fonction. Le coût actuel de construction est O(M²N), évaluation O(MN), stockage O(MN). Le budget de niveau est limité à 30, limite de nœuds configurable. La réduction asymptotique du nombre de points est typiquement O(2^L L^(N-1)) contre O(2^(LN)), à dimension fixée. La précision dépend de la régularité mixte.

(course-fr-adaptive-grid)=
### Raffinement adaptatif

{ref}`English version <course-en-adaptive-grid>` · {ref}`API C++ <api-fr-family-adaptive-grid>`

AdaptiveSparseGridInterpolator<T,N> initialise une grille isotrope (initial_level=1), puis sélectionne le bloc actif de plus grand surplus maximal. Un enfant est admissible lorsque tous ses prédécesseurs immédiats sont développés. Les blocs actifs contribuent déjà à l'interpolant. Options : tolerance, max_level (somme des niveaux), max_evaluations, initial_level et mode. Une norme personnalisée permet les valeurs vectorielles. diagnostics fournit evaluations, frontier_indicator et status : ToleranceReached, EvaluationBudget ou LevelLimit. La somme des indicateurs de frontière est heuristique : une fonction nulle aux points initiaux peut être grande ailleurs. Le raffinement est dimensionnel, pas spatial local. Le budget insuffisant pour l'initialisation provoque une erreur. Les transformations hiérarchiques rapides restent à développer.

## Contrats numériques

None signifie extension constante (clamp par axe sur grille), Linear prolonge la tangente ou la cellule linéaire selon la méthode, Polynomial continue le polynôme de bord, Throw rejette la requête hors domaine. Les produits tensoriels peuvent inclure des termes croisés hors domaine. Pour les grilles creuses, Linear et Polynomial prolongent les cellules linéaires. Les méthodes dispersées ont leur propre contrat hors enveloppe convexe. Ne jamais confondre extrapolation numérique et modèle physique.

Les dérivées normales d'une extension constante sont nulles hors domaine. Les dérivées aux ruptures sont unilatérales. Les données partagées ne doivent pas être modifiées par un alias externe pendant l'évaluation. Les coordonnées non finies, formes incompatibles, axes dégénérés et débordements sont contrôlés selon les API; la finitude des valeurs génériques reste une responsabilité de l'appelant.

## Travaux pratiques C++

Tous les exemples supposent #include <interpolation.hpp> et using namespace interpolation;.

### Table bidimensionnelle

```cpp
using I = BilinearInterpolator<double>;
I::Axes axes{{{0., 2.}, {0., 3.}}};
I table(axes, {0., 3., 4., 7.});
auto v = table.eval({{1., 1.5}}); // 3.5
auto g = table.gradient({{1., 1.5}}); // (2,1)
```

Les valeurs représentent f(x,y)=2x+y. Le dernier axe est rapide : ici offset=i*2+j. Localiser chaque axe, normaliser les fractions puis contracter les valeurs. Pour f=xy, le multilinéaire reste exact, contrairement au simplexe linéaire en général.

### Spline cubique et conditions de bord

```cpp
CubicSplineInterpolator<double> s(
    {0., 1., 2.}, {0., 1., 8.}, 0., 12.);
auto v = s.eval(1.5); // 3.375
auto d = s.derivative(1.5); // 6.75
```

Pour f=x³, les pentes de bord sont 0 et 12. La spline clamped reproduit exactement le cubique. Comparer à Natural : la courbure au dernier nœud est imposée à zéro, contrairement à celle du vrai cubique.

### Coefficients B-spline

```cpp
BSplineInterpolator<double> s({0,0,0,1,1,1},2,{0,0,1});
auto v = s.eval(.5); // .25
auto check = s.eval_de_boor(.5); // .25
```

Ce vecteur ouvert produit les bases de Bernstein quadratiques. Les trois coefficients ne sont pas trois échantillons arbitraires. Cox-de Boor construit les poids, de Boor mélange les coefficients. Avec Eigen, fit_bspline résout la collocation ou les moindres carrés.

### Mesures irrégulières

```cpp
using I = IDWInterpolator<double,2>;
I::Options o; o.power=2;
I s({{{0,0}},{{2,0}},{{0,2}}},{1,3,5},o);
auto v=s.eval({{1,1}}); // 3
```

Les distances sont égales, donc les poids aussi. Un point exactement échantillonné retourne sa valeur avant division. Mélanger mètres et secondes sans échelle physique rend la métrique arbitraire. Pour les RBF, utiliser RBFInterpolator<double,2>::fit(points,values,options) avec Eigen; vérifier rang, résidu et erreur sur points indépendants.

### Échantillonnage multidimensionnel

```cpp
using I=SparseGridInterpolator<double,2>;
auto g=std::make_shared<I::Grid>(
    I::Point{{0,0}},I::Point{{1,1}},3);
auto s=I::from_function(g,[](const I::Point& p){
    return p[0]*p[0]+p[1]*p[1];
});
```

La grille contient 37 nœuds au lieu de 81 pour la grille tensorielle de niveau 3. Avec la variante adaptative, examiner diagnostics().status et evaluations. Un faible indicateur peut masquer des interactions non échantillonnées.

## Exercices de validation scientifique

1. Reproduire les constantes, fonctions affines et polynômes du degré maximal admissible. Fournir les dérivées exactes lorsque nécessaire.
2. Sur grille non uniforme, comparer dérivées analytiques et différences finies centrées loin des nœuds. Faire varier le pas de différentiation.
3. Pour sin(x) sur [0,1], diviser le pas par deux et mesurer l'erreur maximale sur une grille indépendante. Estimer l'ordre log(E_h/E_(h/2))/log(2).
4. Comparer les limites à gauche et à droite de chaque nœud : distinguer C0, C1, C2.
5. Tester séparément les extrapolations : clamp, tangente, polynôme et rejet.
6. Comparer IDW et RBF sur points indépendants en variant échelles, forme et régularisation.
7. Comparer grilles creuses et pleines à budget de points égal. Mesurer séparément construction et évaluation.

Utiliser tolérances absolues et relatives, graines aléatoires fixes, noter compilateur, configuration Eigen et type numérique. Une suite de tests réussie ne certifie pas tous les cas possibles.

## Bibliographie

- C. de Boor, A Practical Guide to Splines, Springer.
- L. N. Trefethen, Approximation Theory and Approximation Practice, SIAM.
- H. Wendland, Scattered Data Approximation, Cambridge University Press.
- H.-J. Bungartz et M. Griebel, Sparse grids, Acta Numerica, 2004.
