from typing import TYPE_CHECKING, overload

from sympy import Expr, I, ImmutableMatrix, Matrix, MatrixBase, MatrixExpr, S, sympify

if TYPE_CHECKING:
    from lib.type_aliases import (
        Complex,
        Direction,
        FinitePoint,
        Line,
        Point,
        PointVector,
        Real,
    )

#: The zero vector `(0 : 0 : 0)`. It doesn't represent any point. Functions
#: return it when the resulting point is undefined.
ZERO_POINT: ImmutableMatrix = ImmutableMatrix([0, 0, 0])

#: The point at (0, 0)
ORIGIN: ImmutableMatrix = ImmutableMatrix([0, 0, 1])

#: The circular points at infinity `(1 : i : 0)` and `(1 : -i : 0)`, also
#: known as cyclic or isotropic points. They are complex conjugates of each
#: other, and define Euclidean notions projectively, also for complex
#: coordinates:
#:  - [Circular conics](#conic_classes.is_circular) are exactly the conics
#:    whose [ideal points](#conic.ideal_points) they are.
#:  - Two lines are perpendicular if the
#:    [orthogonal involution](https://mathworld.wolfram.com/OrthogonalInvolution.html),
#:    whose fixed points are the circular points, pairs their ideal points,
#:    i.e. `a₁a₂ + b₁b₂ = 0`.
#:  - The finite lines through them,
#:    [isotropic lines](#line.is_isotropic_line), are perpendicular to
#:    themselves.
#:
#: https://en.wikipedia.org/wiki/Circular_points_at_infinity
CIRCULAR_POINTS: tuple[ImmutableMatrix, ImmutableMatrix] = (
    ImmutableMatrix([1, I, 0]),
    ImmutableMatrix([1, -I, 0]),
)


def ideal_point[F: Real | Complex](x: F, y: F) -> PointVector[F]:
    """Creates an ideal point at the given direction."""
    return Matrix([x, y, 0])


def ideal_point_on_line[F: Real | Complex](line: Line[F]) -> PointVector[F]:
    """Returns the coordinates of the ideal point on the line.

    The first two coordinates specify the line's direction. The third one is always
    zero.

    If the line is the ideal line, returns `[0, 0, 0]ᵀ`.
    """
    return ideal_point(line[1], -line[0])


# Generic rather than FinitePoint[Complex]: mypy rejects passing list[F] as
# list[Complex], since lists are invariant.
def point_to_xy[F: Real | Complex](point: FinitePoint[F]) -> tuple[Expr, Expr]:
    """Computes the Euclidean coordinates of a projective point as an `(x, y)` tuple.

    The coordinates are real for real points.
    """
    if len(point) not in (2, 3):
        raise ValueError("The point must be a 2D or 3D vector, list or tuple.")
    x, y, *z = Matrix(point).flat()
    z = z[0] if z else S.One
    return x / z, y / z


def direction_to_xy(direction: Direction) -> tuple[Expr, Expr]:
    """Returns the components of a 2D direction vector or an ideal point.

    Raises `ValueError` if the third coordinate is provably non-zero.
    """
    if isinstance(direction, MatrixBase):
        dx, dy, *rest = direction.flat()
    else:
        dx, dy, *rest = map(sympify, direction)
    if len(rest) > 1 or (rest and rest[0].is_zero is False):
        raise ValueError("The direction must be a 2D vector or an ideal point.")
    return dx, dy


@overload
def point_to_vec3[F: Real | Complex](point: Point[F]) -> PointVector[F]: ...
@overload
def point_to_vec3(point: MatrixExpr) -> PointVector[Complex] | MatrixExpr: ...
def point_to_vec3[F: Real | Complex](
    point: Point[F] | MatrixExpr,
) -> PointVector[F] | MatrixExpr:
    """Computes the homogeneous coordinates of a projective point.

    Returns 3D column vectors as they are, without copying, and transposes 3D row
    vectors to columns.
    """
    if isinstance(point, (tuple, list)):
        if len(point) == 2:
            return Matrix([point[0], point[1], 1])
        if len(point) == 3:
            return Matrix(point)
    elif point.shape in ((2, 1), (1, 2)):
        return Matrix([point[0], point[1], 1])
    elif point.shape == (3, 1):
        return point
    elif point.shape == (1, 3):
        return point.T
    raise ValueError("The point must be a 2D or 3D vector, list or tuple.")


def centroid(*points: FinitePoint[Complex]) -> Matrix:
    """Computes the centroid of a set of points.

    Returns the point's coordinates as a 2D column vector, which is real for real
    points.
    """
    n = len(points)
    if n == 0:
        raise ValueError("At least one point must be provided.")
    cx: Expr = S.Zero
    cy: Expr = S.Zero
    for p in points:
        x, y = point_to_xy(p)
        cx += x
        cy += y
    return Matrix([cx / n, cy / n])


def perpendicular_foot[F: Real | Complex](
    point: Point[F],
    line: Line[F],
) -> PointVector[F]:
    """Computes the foot of the perpendicular through a point to a line.

    Special cases:
    - Returns the line's ideal point if `point` is ideal, or if `line` is
      [isotropic](#line.is_isotropic_line).
    - Returns `[0, 0, 0]ᵀ` if the foot is undefined: for the ideal line, for the ideal
      point in the line's normal direction, and for a point on an isotropic line.

    *Formula*: <https://en.wikipedia.org/wiki/Distance_from_a_point_to_a_line>
    """
    p = point_to_vec3(point)
    a, b, _ = line.flat()
    return (a**2 + b**2) * p - line.dot(p) * Matrix([a, b, 0])
