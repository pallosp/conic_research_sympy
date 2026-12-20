from typing import TYPE_CHECKING

from sympy import Expr, ImmutableMatrix, acos, sqrt

from lib.central_conic import conic_from_foci_and_radius, shrink_conic_to_zero
from lib.conic_direction import ConicNormFactor, conjugate_eigenvalue
from lib.distance import point_point_distance
from lib.matrix import conic_coefficients

if TYPE_CHECKING:
    from lib.type_aliases import Conic, FinitePoint

#: The x² - y² = 1 hyperbola.
#: https://en.wikipedia.org/wiki/Unit_hyperbola
UNIT_HYPERBOLA: ImmutableMatrix = ImmutableMatrix.diag([1, -1, -1])


def hyperbola_from_foci_and_point(
    focus1: FinitePoint,
    focus2: FinitePoint,
    point: FinitePoint,
) -> Conic:
    """Constructs a hyperbola from its focus points and an incident point.

    *Formula*:
    [research/construction/conic_from_foci_and_radius.py](../src/research/construction/conic_from_foci_and_radius.py)
    """
    r = (point_point_distance(focus1, point) - point_point_distance(focus2, point)) / 2
    return conic_from_foci_and_radius(focus1, focus2, r)


def asymptote_focal_axis_angle(hyperbola: Conic) -> Expr:
    """Computes the angle between the axis and an asymptote of a hyperbola.

    Return values for other conics:
    - *non-degenarate conics*
      - parabolas: 0
      - real and imaginary circles: infinity
      - other real ellipses: imaginary angle (`acos(x)`; `x > 1`)
      - non-circular complex ellipses: complex angle
    - *point conics*
      - zero-radius circles: infinity
      - non-circular finite point conics: imaginary angle
      - ideal point conics: 0
    - *line pairs*
       - crossing lines: positive angle; α or π/2-α depending on the lines'
         directions
       - parallel lines, double lines: 0
       - conics containing the ideal line: `nan`

    *Identities*:
    - asymptote_focal_axis_angle = acos(1 / [eccentricity](#conic.eccentricity))

    *Research*:
    [research/conic_properties/asymptote_angle.py](../src/research/conic_properties/asymptote_angle.py)
    """
    a, b, c, *_ = conic_coefficients(hyperbola)
    s = sqrt(((a - c) ** 2 + 4 * b**2).factor())
    norm_sign = ConicNormFactor(hyperbola)
    return acos(sqrt(-norm_sign * conjugate_eigenvalue(hyperbola) / s))


def asymptote_conic(hyperbola: Conic) -> Conic:
    """Computes the line pair conic representing the hyperbola's asymptotes.

    Turns ellipses into point conics at their center, preserving the axis
    directions. The function is equivalent to
    [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero).

    For non-degenerate hyperbolas, the asymptotes are the tangents through
    the center:
    [tangent_pair_conic](#conic.tangent_pair_conic)`(hyperbola, center)`.

    *Research*:
    [research/construction/asymptote_conic.py](../src/research/construction/asymptote_conic.py)
    """
    return shrink_conic_to_zero(hyperbola)
