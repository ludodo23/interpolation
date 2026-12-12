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

Interpolators
-------------

Hermite derivatives, continuity and extrapolation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Inside the knot range, ``derivative()`` and ``second_derivative()`` evaluate
the corresponding derivatives of the selected polynomial segment. At an
interior knot, cubic Hermite matches the value and first derivative on both
sides (C1), but its second derivative may jump. At such a knot,
``second_derivative()`` uses the segment to the right. Quintic Hermite also
matches the second derivative on both sides (C2).

For cubic and quintic Hermite interpolators, the default mode
``ExtrapolationMode::None`` extends ``eval()`` with the nearest endpoint
value. For finite samples, ``derivative()`` and ``second_derivative()``
return zero strictly outside the knot range. Exactly at either endpoint,
they return the derivatives of the adjacent interior segment. These values
are one-sided: a nonzero endpoint slope means the constant extension is not
differentiable there. In ``ExtrapolationMode::Polynomial``, evaluation and
both derivatives instead follow the first or last segment beyond the domain.

The regression tests compare values and both derivatives against analytic
cubic and quintic polynomials at multiple points in every segment of a
non-uniform grid. Piecewise polynomial fixtures check the left and right
limits at interior joins, including a deliberate jump in the cubic second
derivative. Endpoint tests cover the knot itself, the nearest representable
points inside and outside, and polynomial continuation farther outside, on
both a two-knot grid and a multi-segment grid.

.. doxygenclass:: interpolation::Interpolator
   :project: interpolation_fr
   :no-link:
   :members:

:ref:`Theory (EN) <course-en-linear>` · :ref:`Théorie (FR) <course-fr-linear>`

.. doxygenclass:: interpolation::LinearInterpolator
   :project: interpolation_fr
   :no-link:
   :members:

:ref:`Theory (EN) <course-en-cubic-hermite>` · :ref:`Théorie (FR) <course-fr-cubic-hermite>`

.. doxygenclass:: interpolation::CubicHermiteInterpolator
   :project: interpolation_fr
   :no-link:
   :members:

:ref:`Theory (EN) <course-en-quintic-hermite>` · :ref:`Théorie (FR) <course-fr-quintic-hermite>`

.. doxygenclass:: interpolation::QuinticHermiteInterpolator
   :project: interpolation_fr
   :no-link:
   :members:

:ref:`Theory (EN) <course-en-catmull-rom>` · :ref:`Théorie (FR) <course-fr-catmull-rom>`

.. doxygenclass:: interpolation::CatmullRomInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


Familles d'interpolation
------------------------

The following index links each family to its mathematical course. Generated class members are included below. Eigen-dependent APIs require Eigen in consumer builds.

.. _api-fr-family-linear:

Linear
~~~~~~

``interpolation::LinearInterpolator``

:ref:`Theory (EN) <course-en-linear>` · :ref:`Théorie (FR) <course-fr-linear>`

Key methods: :cpp:func:`interpolation::LinearInterpolator::eval`



.. _api-fr-family-quadratic:

Quadratic Lagrange
~~~~~~~~~~~~~~~~~~

``interpolation::QuadraticInterpolator``

:ref:`Theory (EN) <course-en-quadratic>` · :ref:`Théorie (FR) <course-fr-quadratic>`

Key methods: :cpp:func:`interpolation::QuadraticInterpolator::eval`

.. doxygenclass:: interpolation::QuadraticInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-cubic-hermite:

Cubic Hermite
~~~~~~~~~~~~~

``interpolation::CubicHermiteInterpolator``

:ref:`Theory (EN) <course-en-cubic-hermite>` · :ref:`Théorie (FR) <course-fr-cubic-hermite>`

Key methods: :cpp:func:`interpolation::CubicHermiteInterpolator::eval`



.. _api-fr-family-catmull-rom:

Catmull–Rom
~~~~~~~~~~~

``interpolation::CatmullRomInterpolator``

:ref:`Theory (EN) <course-en-catmull-rom>` · :ref:`Théorie (FR) <course-fr-catmull-rom>`

Key methods: :cpp:func:`interpolation::CatmullRomInterpolator::eval`



.. _api-fr-family-quintic-hermite:

Quintic Hermite
~~~~~~~~~~~~~~~

``interpolation::QuinticHermiteInterpolator``

:ref:`Theory (EN) <course-en-quintic-hermite>` · :ref:`Théorie (FR) <course-fr-quintic-hermite>`

Key methods: :cpp:func:`interpolation::QuinticHermiteInterpolator::eval`



.. _api-fr-family-chebyshev:

Piecewise Chebyshev
~~~~~~~~~~~~~~~~~~~

``interpolation::PiecewiseChebyshevInterpolator``

:ref:`Theory (EN) <course-en-chebyshev>` · :ref:`Théorie (FR) <course-fr-chebyshev>`

Key methods: :cpp:func:`interpolation::PiecewiseChebyshevInterpolator::eval`

.. doxygenclass:: interpolation::PiecewiseChebyshevInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-multilinear:

Multilinear
~~~~~~~~~~~

``interpolation::MultilinearInterpolator``

:ref:`Theory (EN) <course-en-multilinear>` · :ref:`Théorie (FR) <course-fr-multilinear>`

Key methods: :cpp:func:`interpolation::MultilinearInterpolator::eval`

.. doxygenclass:: interpolation::MultilinearInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-tensor-lagrange:

Tensor Lagrange
~~~~~~~~~~~~~~~

``interpolation::AnisotropicTensorLagrangeInterpolator``

:ref:`Theory (EN) <course-en-tensor-lagrange>` · :ref:`Théorie (FR) <course-fr-tensor-lagrange>`

Key methods: :cpp:func:`interpolation::AnisotropicTensorLagrangeInterpolator::eval`

.. doxygenclass:: interpolation::AnisotropicTensorLagrangeInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-tensor-hermite:

Tensor Hermite
~~~~~~~~~~~~~~

``interpolation::TensorHermiteInterpolator``

:ref:`Theory (EN) <course-en-tensor-hermite>` · :ref:`Théorie (FR) <course-fr-tensor-hermite>`

Key methods: :cpp:func:`interpolation::TensorHermiteInterpolator::eval`

.. doxygenclass:: interpolation::TensorHermiteInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-simplex:

3. Simplex interpolation
~~~~~~~~~~~~~~~~~~~~~~~~

``interpolation::SimplexInterpolator``, ``interpolation::RectilinearSimplexInterpolator``, ``interpolation::SimplexLagrangeInterpolator``

:ref:`Theory (EN) <course-en-simplex>` · :ref:`Théorie (FR) <course-fr-simplex>`

Key methods: :cpp:func:`interpolation::SimplexInterpolator::eval`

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

:ref:`Theory (EN) <course-en-splines>` · :ref:`Théorie (FR) <course-fr-splines>`

Key methods: :cpp:func:`interpolation::CubicSplineInterpolator::eval`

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

:ref:`Theory (EN) <course-en-bsplines>` · :ref:`Théorie (FR) <course-fr-bsplines>`

Key methods: :cpp:func:`interpolation::BSplineInterpolator::eval`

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

:ref:`Theory (EN) <course-en-idw>` · :ref:`Théorie (FR) <course-fr-idw>`

Key methods: :cpp:func:`interpolation::IDWInterpolator::eval`

.. doxygenclass:: interpolation::IDWInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-rbf:

Radial basis functions
~~~~~~~~~~~~~~~~~~~~~~

``interpolation::RBFInterpolator``

:ref:`Theory (EN) <course-en-rbf>` · :ref:`Théorie (FR) <course-fr-rbf>`

Key methods: :cpp:func:`interpolation::RBFInterpolator::eval`

.. doxygenclass:: interpolation::RBFInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-sparse-grid:

6. Sparse grids
~~~~~~~~~~~~~~~

``interpolation::SparseGridInterpolator``

:ref:`Theory (EN) <course-en-sparse-grid>` · :ref:`Théorie (FR) <course-fr-sparse-grid>`

Key methods: :cpp:func:`interpolation::SparseGridInterpolator::eval`

.. doxygenclass:: interpolation::SparseGridInterpolator
   :project: interpolation_fr
   :no-link:
   :members:


.. _api-fr-family-adaptive-grid:

Dimension-adaptive sparse grids
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``interpolation::AdaptiveSparseGridInterpolator``

:ref:`Theory (EN) <course-en-adaptive-grid>` · :ref:`Théorie (FR) <course-fr-adaptive-grid>`

Key methods: :cpp:func:`interpolation::AdaptiveSparseGridInterpolator::eval`, :cpp:func:`interpolation::AdaptiveSparseGridInterpolator::diagnostics`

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
