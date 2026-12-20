from typing import TYPE_CHECKING

from sympy import Expr, Matrix, MatrixBase, MatrixExpr, sqrt

from lib.line import are_parallel
from lib.point import point_to_vec3, point_to_xy

if TYPE_CHECKING:
    from lib.type_aliases import FinitePoint, Line, Point


def point_point_distance(
    point1: Point,
    point2: Point,
) -> Expr:
    """Computes the distance between two points.

    The result doesn't depend on the points' homogeneous scaling. For complex
    points it's the principal square root of the squared distance.

    Special cases:
     - the distance between finite and ideal points is infinity
     - the distance between two ideal points is `nan`
    """
    x1, y1, z1 = point_to_vec3(point1).flat()
    x2, y2, z2 = point_to_vec3(point2).flat()
    return sqrt(
        ((x2 * z1 - x1 * z2) ** 2 + (y2 * z1 - y1 * z2) ** 2) / (z1 * z2) ** 2,
    )


def point_line_distance(point: FinitePoint, line: Line | MatrixExpr) -> Expr:
    """Computes the signed distance between a point and a projective line.

    *Sign*: positive on the side the line's [normal vector](#line.line_normal)
    points to, negative on the other side. Negating the line flips the sign.

    Special cases:
     - the distance between finite points and the ideal line is `zoo` (unsigned
       infinity)
     - the distance between ideal points and any line is `nan`
    """
    if not isinstance(line, MatrixBase):
        line = Matrix(line)
    x, y = point_to_xy(point)
    a, b, c = line.flat()
    return (a * x + b * y + c) / sqrt(a * a + b * b)


def parallel_line_distance(line1: Line, line2: Line) -> Expr:
    """Computes the signed distance between two parallel lines.

    The return value is positive if the two lines have the same direction,
    negative otherwise.

    Special cases:
    - Returns infinity if one of the lines is the ideal line.
    - Returns `nan` if both lines are ideal lines.
    - Raises a `ValueError` if the lines are provably not parallel.
    - Returns an unspecified value if the lines cross at a finite point, but
      Sympy cannot prove this fact.
    """
    if are_parallel(line1, line2) is False:
        raise ValueError("The lines must be parallel")
    a1, b1, c1 = line1.flat()
    a2, b2, c2 = line2.flat()
    return sqrt((a1 * c2 - a2 * c1) ** 2 + (b1 * c2 - b2 * c1) ** 2) / (
        a1 * a2 + b1 * b2
    )
