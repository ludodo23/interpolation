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

.. doxygenclass:: interpolation::Interpolator
   :project: interpolation
   :members:

.. doxygenclass:: interpolation::LinearInterpolator
   :project: interpolation
   :members:

.. doxygenclass:: interpolation::CubicHermiteInterpolator
   :project: interpolation
   :members:

.. doxygenclass:: interpolation::QuinticHermiteInterpolator
   :project: interpolation
   :members:

.. doxygenclass:: interpolation::CatmullRomInterpolator
   :project: interpolation
   :members:
