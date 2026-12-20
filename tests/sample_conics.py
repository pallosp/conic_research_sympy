"""Sample conics, one per conic type, for tests where only the type matters.

A sample's type is its name, its central, degenerate and circular flags, and a real
matrix. Assert only type-level facts and identities, never instance values like a
center, a radius, or whether a hyperbola is rectangular: changing a sample must not
break any test. `sample_conics()` selects samples by flags for
`pytest.mark.parametrize`.

The samples are in general position (off the origin, not axis-aligned) and have small
rational properties (or imaginary multiples), for fast, exact checks.
"""

import pytest
from sympy import I, Matrix

from lib.central_conic import shrink_conic_to_zero
from lib.circle import circle
from lib.conic import conic_from_focus_and_directrix
from lib.degenerate_conic import double_line_conic, line_pair_conic, point_conic
from lib.ellipse import ellipse
from lib.line import IDEAL_LINE
from lib.point import ideal_point

# radii 5, 4; linear eccentricity 3
ELLIPSE = ellipse((1, 2), 5, 4, r1_direction=(2, 1))
# radii 4, 3i; linear eccentricity 5
HYPERBOLA = ellipse((4, 6), 4, 3 * I, r1_direction=(2, 1))
# radii 4i, 5i; linear eccentricity 3
IMAGINARY_ELLIPSE = ellipse((1, 2), 4 * I, 5 * I, r1_direction=(2, 1))
# focal parameter 16/5
PARABOLA = conic_from_focus_and_directrix((1, 2), Matrix([3, 4, 5]), 1)
CIRCLE = circle((1, 2), r=3)
IMAGINARY_CIRCLE = circle((1, 2), r=3 * I)
ZERO_RADIUS_CIRCLE = circle((1, 2), r=0)
FINITE_POINT_CONIC = shrink_conic_to_zero(ELLIPSE)
# Line normals and directions are Pythagorean (lengths 5, 13) to avoid radicals.
CROSSING_LINES = line_pair_conic(Matrix([3, 4, 5]), Matrix([5, -12, 6]))
PARALLEL_LINES = line_pair_conic(Matrix([3, 4, 5]), Matrix([3, 4, -6]))
DOUBLE_FINITE_LINE = double_line_conic(Matrix([3, 4, 5]))
IDEAL_POINT_CONIC = point_conic(ideal_point(3, 4))
LINE_AND_IDEAL_LINE = line_pair_conic(Matrix([3, 4, 5]), IDEAL_LINE)

# (id, conic, central, degenerate, circular)
_SAMPLES = [
    ("ellipse", ELLIPSE, True, False, False),
    ("hyperbola", HYPERBOLA, True, False, False),
    ("imaginary ellipse", IMAGINARY_ELLIPSE, True, False, False),
    ("parabola", PARABOLA, False, False, False),
    ("circle", CIRCLE, True, False, True),
    ("imaginary circle", IMAGINARY_CIRCLE, True, False, True),
    ("finite point conic", FINITE_POINT_CONIC, True, True, False),
    ("zero-radius circle", ZERO_RADIUS_CIRCLE, True, True, True),
    ("crossing lines", CROSSING_LINES, True, True, False),
    ("parallel lines", PARALLEL_LINES, False, True, False),
    ("double finite line", DOUBLE_FINITE_LINE, False, True, False),
    ("ideal point conic", IDEAL_POINT_CONIC, False, True, False),
    ("line and ideal line", LINE_AND_IDEAL_LINE, False, True, False),
]


def sample_conics(
    *,
    central: bool | None = None,
    degenerate: bool | None = None,
    circular: bool | None = None,
):
    """Returns the sample conics with the given properties, as `pytest.param`s.

    `None` means no filtering by that property.
    """
    return [
        pytest.param(conic, id=id_)
        for id_, conic, is_central, is_degenerate, is_circular in _SAMPLES
        if central in (None, is_central)
        and degenerate in (None, is_degenerate)
        and circular in (None, is_circular)
    ]
