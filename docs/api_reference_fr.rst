Référence API
=============

Fonctions utilitaires
---------------------

.. doxygenfunction:: interpolation::version
   :project: interpolation_fr
   :no-link:

.. doxygenfunction:: interpolation::lerp
   :project: interpolation_fr
   :no-link:

.. doxygenfunction:: interpolation::clamp
   :project: interpolation_fr
   :no-link:

Stratégies de recherche d'intervalles
-------------------------------------

.. doxygenclass:: interpolation::IntervalSearch
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::BinarySearchInterval
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::LinearCachedIntervalSearch
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::UniformGridIntervalSearch
   :project: interpolation_fr
   :no-link:
   :members:

Interpolateurs
--------------

Dérivées de Hermite, continuité et extrapolation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Dans le domaine des nœuds, les méthodes de dérivation évaluent le polynôme du segment sélectionné. Hermite cubique assure un raccord C1 et Hermite quintique un raccord C2. Au nœud intérieur, la dérivée seconde cubique utilise le segment de droite.

Le mode None prolonge la valeur par une constante ; les dérivées sont nulles strictement hors domaine. Aux extrémités, les dérivées sont celles du segment intérieur. Le mode Polynomial prolonge le polynôme du segment extrême.

Les tests comparent les valeurs et dérivées à des polynômes analytiques sur des grilles non uniformes et vérifient les limites aux raccords.

.. _extrapolation-mode:

.. doxygenenum:: interpolation::ExtrapolationMode
   :project: interpolation_fr

.. doxygenclass:: interpolation::Interpolator
   :project: interpolation_fr
   :no-link:
   :members:

:ref:`Théorie (EN) <course-en-linear>` · :ref:`Théorie (FR) <course-fr-linear>`

.. _classinterpolation_1_1LinearInterpolator:

.. doxygenclass:: interpolation::LinearInterpolator
   :project: interpolation_fr
   :no-link:
   :members:

:ref:`Théorie (EN) <course-en-cubic-hermite>` · :ref:`Théorie (FR) <course-fr-cubic-hermite>`

.. _classinterpolation_1_1CubicHermiteInterpolator:

.. doxygenclass:: interpolation::CubicHermiteInterpolator
   :project: interpolation_fr
   :no-link:
   :members:

:ref:`Théorie (EN) <course-en-quintic-hermite>` · :ref:`Théorie (FR) <course-fr-quintic-hermite>`

.. _classinterpolation_1_1QuinticHermiteInterpolator:

.. doxygenclass:: interpolation::QuinticHermiteInterpolator
   :project: interpolation_fr
   :no-link:
   :members:

:ref:`Théorie (EN) <course-en-catmull-rom>` · :ref:`Théorie (FR) <course-fr-catmull-rom>`

.. _classinterpolation_1_1CatmullRomInterpolator:

.. doxygenclass:: interpolation::CatmullRomInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


Familles d'interpolation
------------------------

Cet index relie chaque famille à son cours mathématique. Les membres des classes sont extraits automatiquement. Les API optionnelles nécessitent Eigen lors de la compilation.

.. _api-fr-family-linear:

Linear
~~~~~~

``interpolation::LinearInterpolator``

:ref:`Théorie (EN) <course-en-linear>` · :ref:`Théorie (FR) <course-fr-linear>`

Méthodes principales : ``interpolation::LinearInterpolator::eval``



.. _api-fr-family-quadratic:

Quadratic Lagrange
~~~~~~~~~~~~~~~~~~

``interpolation::QuadraticInterpolator``

:ref:`Théorie (EN) <course-en-quadratic>` · :ref:`Théorie (FR) <course-fr-quadratic>`

Méthodes principales : ``interpolation::QuadraticInterpolator::eval``

.. doxygenclass:: interpolation::QuadraticInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-cubic-hermite:

Cubic Hermite
~~~~~~~~~~~~~

``interpolation::CubicHermiteInterpolator``

:ref:`Théorie (EN) <course-en-cubic-hermite>` · :ref:`Théorie (FR) <course-fr-cubic-hermite>`

Méthodes principales : ``interpolation::CubicHermiteInterpolator::eval``



.. _api-fr-family-catmull-rom:

Catmull–Rom
~~~~~~~~~~~

``interpolation::CatmullRomInterpolator``

:ref:`Théorie (EN) <course-en-catmull-rom>` · :ref:`Théorie (FR) <course-fr-catmull-rom>`

Méthodes principales : ``interpolation::CatmullRomInterpolator::eval``



.. _api-fr-family-quintic-hermite:

Quintic Hermite
~~~~~~~~~~~~~~~

``interpolation::QuinticHermiteInterpolator``

:ref:`Théorie (EN) <course-en-quintic-hermite>` · :ref:`Théorie (FR) <course-fr-quintic-hermite>`

Méthodes principales : ``interpolation::QuinticHermiteInterpolator::eval``



.. _api-fr-family-chebyshev:

Piecewise Chebyshev
~~~~~~~~~~~~~~~~~~~

``interpolation::PiecewiseChebyshevInterpolator``

:ref:`Théorie (EN) <course-en-chebyshev>` · :ref:`Théorie (FR) <course-fr-chebyshev>`

Méthodes principales : ``interpolation::PiecewiseChebyshevInterpolator::eval``

.. doxygenclass:: interpolation::PiecewiseChebyshevInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-multilinear:

Multilinear
~~~~~~~~~~~

``interpolation::MultilinearInterpolator``

:ref:`Théorie (EN) <course-en-multilinear>` · :ref:`Théorie (FR) <course-fr-multilinear>`

Méthodes principales : ``interpolation::MultilinearInterpolator::eval``

.. doxygenclass:: interpolation::MultilinearInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-tensor-lagrange:

Tensor Lagrange
~~~~~~~~~~~~~~~

``interpolation::AnisotropicTensorLagrangeInterpolator``

:ref:`Théorie (EN) <course-en-tensor-lagrange>` · :ref:`Théorie (FR) <course-fr-tensor-lagrange>`

Méthodes principales : ``interpolation::AnisotropicTensorLagrangeInterpolator::eval``

.. doxygenclass:: interpolation::AnisotropicTensorLagrangeInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-tensor-hermite:

Tensor Hermite
~~~~~~~~~~~~~~

``interpolation::TensorHermiteInterpolator``

:ref:`Théorie (EN) <course-en-tensor-hermite>` · :ref:`Théorie (FR) <course-fr-tensor-hermite>`

Méthodes principales : ``interpolation::TensorHermiteInterpolator::eval``

.. doxygenclass:: interpolation::TensorHermiteInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-simplex:

3. Simplex interpolation
~~~~~~~~~~~~~~~~~~~~~~~~

``interpolation::SimplexInterpolator``, ``interpolation::RectilinearSimplexInterpolator``, ``interpolation::SimplexLagrangeInterpolator``

:ref:`Théorie (EN) <course-en-simplex>` · :ref:`Théorie (FR) <course-fr-simplex>`

Méthodes principales : ``interpolation::SimplexInterpolator::eval``

.. doxygenclass:: interpolation::SimplexInterpolator
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::RectilinearSimplexInterpolator
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::SimplexLagrangeInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-splines:

Quadratic and cubic interpolating splines
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``interpolation::QuadraticSplineInterpolator``, ``interpolation::CubicSplineInterpolator``

:ref:`Théorie (EN) <course-en-splines>` · :ref:`Théorie (FR) <course-fr-splines>`

Méthodes principales : ``interpolation::CubicSplineInterpolator::eval``

.. doxygenclass:: interpolation::QuadraticSplineInterpolator
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::CubicSplineInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-bsplines:

B-splines
~~~~~~~~~

``interpolation::BSplineInterpolator``, ``interpolation::TensorBSplineInterpolator``

:ref:`Théorie (EN) <course-en-bsplines>` · :ref:`Théorie (FR) <course-fr-bsplines>`

Méthodes principales : ``interpolation::BSplineInterpolator::eval``

.. doxygenclass:: interpolation::BSplineInterpolator
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::TensorBSplineInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-idw:

Shepard / inverse distance weighting
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``interpolation::IDWInterpolator``

:ref:`Théorie (EN) <course-en-idw>` · :ref:`Théorie (FR) <course-fr-idw>`

Méthodes principales : ``interpolation::IDWInterpolator::eval``

.. doxygenclass:: interpolation::IDWInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-rbf:

Radial basis functions
~~~~~~~~~~~~~~~~~~~~~~

``interpolation::RBFInterpolator``

:ref:`Théorie (EN) <course-en-rbf>` · :ref:`Théorie (FR) <course-fr-rbf>`

Méthodes principales : ``interpolation::RBFInterpolator::eval``

.. doxygenclass:: interpolation::RBFInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-sparse-grid:

6. Sparse grids
~~~~~~~~~~~~~~~

``interpolation::SparseGridInterpolator``

:ref:`Théorie (EN) <course-en-sparse-grid>` · :ref:`Théorie (FR) <course-fr-sparse-grid>`

Méthodes principales : ``interpolation::SparseGridInterpolator::eval``

.. doxygenclass:: interpolation::SparseGridInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-adaptive-grid:

Dimension-adaptive sparse grids
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``interpolation::AdaptiveSparseGridInterpolator``

:ref:`Théorie (EN) <course-en-adaptive-grid>` · :ref:`Théorie (FR) <course-fr-adaptive-grid>`

Méthodes principales : ``interpolation::AdaptiveSparseGridInterpolator::eval``, ``interpolation::AdaptiveSparseGridInterpolator::diagnostics``

.. doxygenclass:: interpolation::AdaptiveSparseGridInterpolator
   :project: interpolation_fr
   :no-link:
   :members:



Géométrie et noyaux numériques
------------------------------

.. doxygenclass:: interpolation::core::RectilinearGrid
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::core::BarycentricMap
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::core::SimplexLagrangeBasis
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::core::BSplineBasis
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::core::ScatteredPointCloud
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::core::SparseGrid
   :project: interpolation_fr
   :no-link:
   :members:

.. doxygenclass:: interpolation::core::SplineSegments
   :project: interpolation_fr
   :no-link:
   :members:
