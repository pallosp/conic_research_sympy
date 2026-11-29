"""Sample conics whose properties are small integers or rationals (or imaginary
multiples of them), for testing the identities between those properties.

They are in general position: off the origin, and not axis-aligned.
"""

import pytest
from sympy import I, Matrix

from lib.central_conic import shrink_conic_to_zero
from lib.circle import circle
from lib.conic import conic_from_focus_and_directrix
from lib.degenerate_conic import line_pair_conic
from lib.ellipse import ellipse

# radii 5, 4; linear eccentricity 3
ELLIPSE = ellipse((1, 2), 5, 4, r1_direction=(2, 1))
# radii 4, 3i; linear eccentricity 5
HYPERBOLA = ellipse((4, 6), 4, 3 * I, r1_direction=(2, 1))
# radii 4i, 5i; linear eccentricity 3
IMAGINARY_ELLIPSE = ellipse((1, 2), 4 * I, 5 * I, r1_direction=(2, 1))
# focal parameter 16/5
PARABOLA = conic_from_focus_and_directrix((1, 2), Matrix([3, 4, 5]), 1)
CIRCLE = circle((1, 2), r=3)
POINT_CONIC = shrink_conic_to_zero(ELLIPSE)
CROSSING_LINES = line_pair_conic(Matrix([1, 2, 3]), Matrix([4, -5, 6]))
PARALLEL_LINES = line_pair_conic(Matrix([1, 2, 3]), Matrix([1, 2, -4]))

# Groups matching the conditions of the documented identities, for parametrized tests

NON_CIRCULAR_CENTRAL_CONICS = [
    pytest.param(ELLIPSE, id="ellipse"),
    pytest.param(HYPERBOLA, id="hyperbola"),
    pytest.param(IMAGINARY_ELLIPSE, id="imaginary ellipse"),
]
NON_DEGENERATE_CENTRAL_CONICS = [
    *NON_CIRCULAR_CENTRAL_CONICS,
    pytest.param(CIRCLE, id="circle"),
]
CENTRAL_CONICS = [
    *NON_DEGENERATE_CENTRAL_CONICS,
    pytest.param(POINT_CONIC, id="point conic"),
    pytest.param(CROSSING_LINES, id="crossing lines"),
]
NON_CIRCULAR_NON_DEGENERATE_CONICS = [
    *NON_CIRCULAR_CENTRAL_CONICS,
    pytest.param(PARABOLA, id="parabola"),
]
NON_CIRCULAR_CONICS = [
    *NON_CIRCULAR_NON_DEGENERATE_CONICS,
    pytest.param(POINT_CONIC, id="point conic"),
    pytest.param(CROSSING_LINES, id="crossing lines"),
    pytest.param(PARALLEL_LINES, id="parallel lines"),
]
ALL_CONICS = [
    *NON_CIRCULAR_CONICS,
    pytest.param(CIRCLE, id="circle"),
]
