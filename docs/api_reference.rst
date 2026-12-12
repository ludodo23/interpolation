API Reference
=============

Utility Functions
-----------------

.. doxygenfunction:: interpolation::version
   :project: interpolation

.. doxygenfunction:: interpolation::lerp
   :project: interpolation

.. doxygenfunction:: interpolation::clamp
   :project: interpolation

Interval Search Strategies
---------------------------

.. doxygenclass:: interpolation::IntervalSearch
   :project: interpolation
   :members:

.. doxygenclass:: interpolation::BinarySearchInterval
   :project: interpolation
   :members:

.. doxygenclass:: interpolation::LinearCachedIntervalSearch
   :project: interpolation
   :members:

.. doxygenclass:: interpolation::UniformGridIntervalSearch
   :project: interpolation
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

.. _extrapolation-mode:

.. doxygenenum:: interpolation::ExtrapolationMode
   :project: interpolation

.. doxygenclass:: interpolation::Interpolator
   :project: interpolation
   :members:

:ref:`Theory (EN) <course-en-linear>` · :ref:`Théorie (FR) <course-fr-linear>`

.. _classinterpolation_1_1LinearInterpolator:

.. doxygenclass:: interpolation::LinearInterpolator
   :project: interpolation
   :members:

:ref:`Theory (EN) <course-en-cubic-hermite>` · :ref:`Théorie (FR) <course-fr-cubic-hermite>`

.. _classinterpolation_1_1CubicHermiteInterpolator:

.. doxygenclass:: interpolation::CubicHermiteInterpolator
   :project: interpolation
   :members:

:ref:`Theory (EN) <course-en-quintic-hermite>` · :ref:`Théorie (FR) <course-fr-quintic-hermite>`

.. _classinterpolation_1_1QuinticHermiteInterpolator:

.. doxygenclass:: interpolation::QuinticHermiteInterpolator
   :project: interpolation
   :members:

:ref:`Theory (EN) <course-en-catmull-rom>` · :ref:`Théorie (FR) <course-fr-catmull-rom>`

.. _classinterpolation_1_1CatmullRomInterpolator:

.. doxygenclass:: interpolation::CatmullRomInterpolator
   :project: interpolation
   :members:


Interpolation families / Familles d'interpolation
-------------------------------------------------

The following index links each family to its mathematical course. Generated class members are included below. Eigen-dependent APIs require Eigen in consumer builds.

.. _api-family-linear:

Linear
~~~~~~

``interpolation::LinearInterpolator``

:ref:`Theory (EN) <course-en-linear>` · :ref:`Théorie (FR) <course-fr-linear>`

Key methods: ``interpolation::LinearInterpolator::eval``



.. _api-family-quadratic:

Quadratic Lagrange
~~~~~~~~~~~~~~~~~~

``interpolation::QuadraticInterpolator``

:ref:`Theory (EN) <course-en-quadratic>` · :ref:`Théorie (FR) <course-fr-quadratic>`

Key methods: ``interpolation::QuadraticInterpolator::eval``

.. doxygenclass:: interpolation::QuadraticInterpolator
   :project: interpolation
   :members:


.. _api-family-cubic-hermite:

Cubic Hermite
~~~~~~~~~~~~~

``interpolation::CubicHermiteInterpolator``

:ref:`Theory (EN) <course-en-cubic-hermite>` · :ref:`Théorie (FR) <course-fr-cubic-hermite>`

Key methods: ``interpolation::CubicHermiteInterpolator::eval``



.. _api-family-catmull-rom:

Catmull–Rom
~~~~~~~~~~~

``interpolation::CatmullRomInterpolator``

:ref:`Theory (EN) <course-en-catmull-rom>` · :ref:`Théorie (FR) <course-fr-catmull-rom>`

Key methods: ``interpolation::CatmullRomInterpolator::eval``



.. _api-family-quintic-hermite:

Quintic Hermite
~~~~~~~~~~~~~~~

``interpolation::QuinticHermiteInterpolator``

:ref:`Theory (EN) <course-en-quintic-hermite>` · :ref:`Théorie (FR) <course-fr-quintic-hermite>`

Key methods: ``interpolation::QuinticHermiteInterpolator::eval``



.. _api-family-chebyshev:

Piecewise Chebyshev
~~~~~~~~~~~~~~~~~~~

``interpolation::PiecewiseChebyshevInterpolator``

:ref:`Theory (EN) <course-en-chebyshev>` · :ref:`Théorie (FR) <course-fr-chebyshev>`

Key methods: ``interpolation::PiecewiseChebyshevInterpolator::eval``

.. doxygenclass:: interpolation::PiecewiseChebyshevInterpolator
   :project: interpolation
   :members:


.. _api-family-multilinear:

Multilinear
~~~~~~~~~~~

``interpolation::MultilinearInterpolator``

:ref:`Theory (EN) <course-en-multilinear>` · :ref:`Théorie (FR) <course-fr-multilinear>`

Key methods: ``interpolation::MultilinearInterpolator::eval``

.. doxygenclass:: interpolation::MultilinearInterpolator
   :project: interpolation
   :members:


.. _api-family-tensor-lagrange:

Tensor Lagrange
~~~~~~~~~~~~~~~

``interpolation::AnisotropicTensorLagrangeInterpolator``

:ref:`Theory (EN) <course-en-tensor-lagrange>` · :ref:`Théorie (FR) <course-fr-tensor-lagrange>`

Key methods: ``interpolation::AnisotropicTensorLagrangeInterpolator::eval``

.. doxygenclass:: interpolation::AnisotropicTensorLagrangeInterpolator
   :project: interpolation
   :members:


.. _api-family-tensor-hermite:

Tensor Hermite
~~~~~~~~~~~~~~

``interpolation::TensorHermiteInterpolator``

:ref:`Theory (EN) <course-en-tensor-hermite>` · :ref:`Théorie (FR) <course-fr-tensor-hermite>`

Key methods: ``interpolation::TensorHermiteInterpolator::eval``

.. doxygenclass:: interpolation::TensorHermiteInterpolator
   :project: interpolation
   :members:


.. _api-family-simplex:

3. Simplex interpolation
~~~~~~~~~~~~~~~~~~~~~~~~

``interpolation::SimplexInterpolator``, ``interpolation::RectilinearSimplexInterpolator``, ``interpolation::SimplexLagrangeInterpolator``

:ref:`Theory (EN) <course-en-simplex>` · :ref:`Théorie (FR) <course-fr-simplex>`

Key methods: ``interpolation::SimplexInterpolator::eval``

.. doxygenclass:: interpolation::SimplexInterpolator
   :project: interpolation
   :members:

.. doxygenclass:: interpolation::RectilinearSimplexInterpolator
   :project: interpolation
   :members:

.. doxygenclass:: interpolation::SimplexLagrangeInterpolator
   :project: interpolation
   :members:


.. _api-family-splines:

Quadratic and cubic interpolating splines
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``interpolation::QuadraticSplineInterpolator``, ``interpolation::CubicSplineInterpolator``

:ref:`Theory (EN) <course-en-splines>` · :ref:`Théorie (FR) <course-fr-splines>`

Key methods: ``interpolation::CubicSplineInterpolator::eval``

.. doxygenclass:: interpolation::QuadraticSplineInterpolator
   :project: interpolation
   :members:

.. doxygenclass:: interpolation::CubicSplineInterpolator
   :project: interpolation
   :members:


.. _api-family-bsplines:

B-splines
~~~~~~~~~

``interpolation::BSplineInterpolator``, ``interpolation::TensorBSplineInterpolator``

:ref:`Theory (EN) <course-en-bsplines>` · :ref:`Théorie (FR) <course-fr-bsplines>`

Key methods: ``interpolation::BSplineInterpolator::eval``

.. doxygenclass:: interpolation::BSplineInterpolator
   :project: interpolation
   :members:

.. doxygenclass:: interpolation::TensorBSplineInterpolator
   :project: interpolation
   :members:


.. _api-family-idw:

Shepard / inverse distance weighting
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``interpolation::IDWInterpolator``

:ref:`Theory (EN) <course-en-idw>` · :ref:`Théorie (FR) <course-fr-idw>`

Key methods: ``interpolation::IDWInterpolator::eval``

.. doxygenclass:: interpolation::IDWInterpolator
   :project: interpolation
   :members:


.. _api-family-rbf:

Radial basis functions
~~~~~~~~~~~~~~~~~~~~~~

``interpolation::RBFInterpolator``

:ref:`Theory (EN) <course-en-rbf>` · :ref:`Théorie (FR) <course-fr-rbf>`

Key methods: ``interpolation::RBFInterpolator::eval``

.. doxygenclass:: interpolation::RBFInterpolator
   :project: interpolation
   :members:


.. _api-family-sparse-grid:

6. Sparse grids
~~~~~~~~~~~~~~~

``interpolation::SparseGridInterpolator``

:ref:`Theory (EN) <course-en-sparse-grid>` · :ref:`Théorie (FR) <course-fr-sparse-grid>`

Key methods: ``interpolation::SparseGridInterpolator::eval``

.. doxygenclass:: interpolation::SparseGridInterpolator
   :project: interpolation
   :members:


.. _api-family-adaptive-grid:

Dimension-adaptive sparse grids
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``interpolation::AdaptiveSparseGridInterpolator``

:ref:`Theory (EN) <course-en-adaptive-grid>` · :ref:`Théorie (FR) <course-fr-adaptive-grid>`

Key methods: ``interpolation::AdaptiveSparseGridInterpolator::eval``, ``interpolation::AdaptiveSparseGridInterpolator::diagnostics``

.. doxygenclass:: interpolation::AdaptiveSparseGridInterpolator
   :project: interpolation
   :members:



Geometry and numerical kernels
------------------------------

.. doxygenclass:: interpolation::core::RectilinearGrid
   :members:

.. doxygenclass:: interpolation::core::BarycentricMap
   :members:

.. doxygenclass:: interpolation::core::SimplexLagrangeBasis
   :members:

.. doxygenclass:: interpolation::core::BSplineBasis
   :members:

.. doxygenclass:: interpolation::core::ScatteredPointCloud
   :members:

.. doxygenclass:: interpolation::core::SparseGrid
   :members:

.. doxygenclass:: interpolation::core::SplineSegments
   :members:
