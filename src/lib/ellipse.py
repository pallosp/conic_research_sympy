from typing import TYPE_CHECKING

from sympy import cos, sin

from lib.central_conic import conic_from_foci_and_radius
from lib.distance import point_point_distance
from lib.matrix import conic_matrix
from lib.point import direction_to_xy, point_to_xy

if TYPE_CHECKING:
    from lib.type_aliases import Complex, Conic, Direction, FinitePoint, Real


def ellipse[F: Real | Complex](
    center: FinitePoint,
    r1: F,
    r2: F,
    *,
    r1_angle: Real | None = None,
    r1_direction: Direction | None = None,
) -> Conic[F]:
    """Constructs an ellipse from its center, radii, and either the direction vector of
    the first radius or its angle to horizontal.

    If neither `r1_angle` nor `r1_direction` is given, `r1` is horizontal. The signs of
    the radii don't matter.

    Result by the radii:

    | `r1`      | `r2`      | result                                    |
    |-----------|-----------|-------------------------------------------|
    | real, ≠ 0 | real, ≠ 0 | ellipse; circle if `r1² = r2²`            |
    | real, ≠ 0 | imaginary | hyperbola with focal axis along `r1`      |
    | imaginary | real, ≠ 0 | hyperbola with focal axis along `r2`      |
    | imaginary | imaginary | imaginary ellipse                         |
    | ≠ 0       | 0         | double line through the center along `r1` |
    | 0         | ≠ 0       | double line through the center along `r2` |
    | 0         | 0         | zero matrix                               |

    `r1_direction` doesn't have to be a unit vector. If it's the zero vector, the result
    is the zero matrix.

    *Formula*:
    [research/construction/ellipse_from_params.py](../src/research/construction/ellipse_from_params.py)
    """
    if (r1_angle is not None) and (r1_direction is not None):
        raise ValueError("Specify either r1_angle or r1_direction, not both.")

    # center
    cx, cy = point_to_xy(center)

    # major axis direction
    dx: Real = 1
    dy: Real = 0
    if r1_angle is not None:
        dx, dy = cos(r1_angle), sin(r1_angle)
    elif r1_direction is not None:
        dx, dy = direction_to_xy(r1_direction)

    a = -(r1**2 * dy**2 + r2**2 * dx**2)
    b = (r1**2 - r2**2) * dx * dy
    c = -(r1**2 * dx**2 + r2**2 * dy**2)
    d = -a * cx - b * cy
    e = -b * cx - c * cy
    f = r1**2 * r2**2 * (dx**2 + dy**2) - d * cx - e * cy

    return conic_matrix(a, b, c, d, e, f)


def ellipse_from_foci_and_point(
    focus1: FinitePoint,
    focus2: FinitePoint,
    point: FinitePoint,
) -> Conic:
    """Constructs an ellipse from its focus points and an incident point.

    Result by the points' positions:

    | foci       | point                       | result                       |
    |------------|-----------------------------|------------------------------|
    | coincident | at the foci                 | zero matrix                  |
    | coincident | elsewhere                   | circle                       |
    | distinct   | between the foci, inclusive | double line through the foci |
    | distinct   | elsewhere                   | ellipse                      |

    The points must be finite. If any of them is ideal, the result contains `nan`
    elements.

    *Formula*:
    [research/construction/ellipse_from_foci_and_point.py](../src/research/construction/ellipse_from_foci_and_point.py)
    """
    r = (point_point_distance(focus1, point) + point_point_distance(focus2, point)) / 2
    return conic_from_foci_and_radius(focus1, focus2, r)
