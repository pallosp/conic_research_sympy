"""Utilities for conic sections in polar parametric form.

Polar conic sections are represented as parametric curves with angle θ, where each point
is the image of a point on the unit circle (`x² + y² = 1`) under a projective
transformation:

```
       ⎡a  b  c⎤   ⎡cos θ⎤
C(θ) = ⎢d  e  f⎥ * ⎢sin θ⎥
       ⎣g  h  i⎦   ⎣  1  ⎦
```
"""

from enum import Enum
from typing import TYPE_CHECKING

from sympy import (
    Expr,
    I,
    ImmutableMatrix,
    Matrix,
    atan2,
    cos,
    sign,
    sin,
    sqrt,
)

from lib.central_conic import conic_center, primary_radius, secondary_radius
from lib.circle import UNIT_CIRCLE
from lib.conic_direction import focal_axis_direction
from lib.matrix import conic_coefficients
from lib.parabola import parabola_focal_param_vector, parabola_focus
from lib.point import point_to_vec3, point_to_xy
from lib.transform import rotate

if TYPE_CHECKING:
    from lib.type_aliases import Conic, Line, Point, PointVector, PolarConic, Real

#: The circle at the origin with radius 1, in polar matrix form.
POLAR_UNIT_CIRCLE: ImmutableMatrix = ImmutableMatrix.eye(3)


class PolarStart(Enum):
    """Specifies which point of a conic in polar form corresponds to angle 0."""

    #: A vertex of the conic.
    VERTEX = 0

    #: A co-vertex of the conic.
    COVERTEX = 1

    #: An ideal point of the conic.
    IDEAL_POINT = 2

    #: An endpoint of the horizontal diameter.
    HORIZONTAL = 3

    #: An endpoint of the vertical diameter.
    VERTICAL = 4


def point_at_angle(polar_conic: PolarConic, theta: Real) -> PointVector:
    """Computes the coordinates of the projective point on a polar conic corresponding
    to a certain angle.
    """
    return polar_conic * Matrix([cos(theta), sin(theta), 1])


def angle_at_point(polar_conic: PolarConic, point: Point) -> Expr:
    """Computes the polar angle corresponding to a point on a polar conic.

    The result is unspecified if the point is not on the conic.
    """
    # adj(P) * point = k * (cos θ, sin θ, 1)
    point = point_to_vec3(point)
    k_cos, k_sin, k = (polar_conic.adjugate() * point).flat()
    return atan2(k_sin / k, k_cos / k)


def tangent_at_angle(polar_conic: PolarConic, angle_radians: Real) -> Line:
    """Computes the tangent line to a polar conic at the given angle.

    *Formula*:
    [research/conic_properties/polar_conic_tangents.py](../src/research/conic_properties/polar_conic_tangents.py)
    """
    adj = polar_conic.adjugate()
    return adj.T * Matrix([cos(angle_radians), sin(angle_radians), -1])


def curvature_sign_at_angle(polar_conic: PolarConic, angle_radians: Real) -> Expr:
    """Tells which direction a polar conic turns at an angle.

    - *Positive*: the curve turns left (counterclockwise).
    - *Negative*: the curve turns right (clockwise).
    - *Zero*: the curve point at the angle is an ideal point.

    *Formula*:
    [research/conic_properties/polar_conic_curvature_sign.py](../src/research/conic_properties/polar_conic_curvature_sign.py)
    """
    g, h, i = polar_conic.row(2).flat()
    det = polar_conic.det()
    return sign((g * cos(angle_radians) + h * sin(angle_radians) + i) * det)


def polar_conic_center(polar_conic: PolarConic) -> PointVector:
    """Computes the projective center of a conic in polar form.

    Equivalent to [projective_conic_center](#conic.projective_conic_center) for
    non-degenerate conics: returns a finite point for ellipses and hyperbolas, the
    ideal point for parabolas.

    *Formula*:
    [research/conic_properties/polar_conic_center.py](../src/research/conic_properties/polar_conic_center.py)
    """
    g, h, i = polar_conic.row(2).flat()
    return polar_conic * Matrix([g, h, -i])


def antipodal_center(polar_conic: PolarConic) -> PointVector:
    """Computes the common point of a polar conic's secants between angles α and α+π.

    It's the image of the unit circle's center under the polar matrix, also known as the
    [Frégier point](http://users.math.uoc.gr/~pamfilos/eGallery/problems/InvolutiveHomography.html)
    of the involution α ↦ α+π on the conic.
    """
    return polar_conic.col(2)


def conic_from_polar_matrix(polar_conic: PolarConic) -> Conic:
    """Transforms a conic from polar to quadratic form.

    The algorithm is essentially applying the polar matrix as a projective
    transformation on the unit circle.
    """
    polar_adjugate = polar_conic.adjugate()
    return polar_adjugate.T * UNIT_CIRCLE * polar_adjugate


def ellipse_to_polar_matrix(
    ellipse: Conic,
    start: PolarStart = PolarStart.HORIZONTAL,
) -> PolarConic:
    """Converts an ellipse to a polar conic matrix representation.

    The resulting polar form has the following properties:
    - The vertices and covertices are separated by an angular distance of π/2.
    - The homogeneous z-coordinates of all points on the curve are equal to 1.
    - The curve goes counterclockwise. To reverse its direction, negate the middle
      column of the matrix.
    - The point corresponding to angle 0 is determined by the `start` parameter, which
      can be `HORIZONTAL`, `VERTICAL`, `VERTEX` or `COVERTEX`.

    Circles have no vertices: use `HORIZONTAL` or `VERTICAL` for them.

    *Identities*:
    - [antipodal_center](#polar_conic.antipodal_center)(ellipse_to_polar_matrix(e)) =
      [conic_center](#central_conic.conic_center)(e)

    *Formula*:
    [research/construction/polar_ellipse.py](../src/research/construction/polar_ellipse.py)
    """
    a, b, c, d, e, _ = conic_coefficients(ellipse)
    disc = b * b - a * c
    cx = (c * d - b * e) / disc
    cy = (a * e - b * d) / disc

    if start == PolarStart.HORIZONTAL:
        det = ellipse.det()
        t = sqrt(-det / a)
        return Matrix(
            [
                [t / sqrt(-disc), -b * t * sign(det) / disc, cx],
                [0, a * t * sign(det) / disc, cy],
                [0, 0, 1],
            ]
        )

    if start == PolarStart.VERTICAL:
        det = ellipse.det()
        t = sqrt(-det / c)
        return Matrix(
            [
                [0, -c * t * sign(det) / disc, cx],
                [t / sqrt(-disc), b * t * sign(det) / disc, cy],
                [0, 0, 1],
            ]
        )

    fd = focal_axis_direction(ellipse)
    cos_a, sin_a, _ = fd / fd.norm()
    r1 = primary_radius(ellipse)
    r2 = secondary_radius(ellipse)

    if start == PolarStart.VERTEX:
        return Matrix(
            [
                [r1 * cos_a, -r2 * sin_a, cx],
                [r1 * sin_a, r2 * cos_a, cy],
                [0, 0, 1],
            ]
        )

    if start == PolarStart.COVERTEX:
        # The vertex form rotated by π/2: columns (c₁, c₂, c₃) become (c₂, -c₁, c₃).
        return Matrix(
            [
                [-r2 * sin_a, -r1 * cos_a, cx],
                [r2 * cos_a, -r1 * sin_a, cy],
                [0, 0, 1],
            ]
        )

    raise ValueError("Unsupported PolarStart value")


def hyperbola_to_polar_matrix(
    hyperbola: Conic,
    start: PolarStart = PolarStart.VERTEX,
) -> PolarConic:
    """Converts a hyperbola to a polar conic matrix representation.

    The resulting polar form has the following properties:
    - The vertices and ideal points are separated by an angular distance of π/2.
    - The point corresponding to angle 0 is determined by the `start` parameter, which
      can be `VERTEX` or `IDEAL_POINT`.

    *Identities*:
    - [antipodal_center](#polar_conic.antipodal_center)(hyperbola_to_polar_matrix(h)) =
      [focal_axis_direction](#conic_direction.focal_axis_direction)(h) — up to scale

    *Formula*:
    [research/construction/polar_hyperbola.py](../src/research/construction/polar_hyperbola.py)
    """
    fd = focal_axis_direction(hyperbola)
    cos_a, sin_a, _ = fd / fd.norm()
    cx, cy = conic_center(hyperbola).flat()
    r1 = primary_radius(hyperbola)
    r2 = secondary_radius(hyperbola)

    if start == PolarStart.VERTEX:
        return Matrix(
            [
                [cx, -I * r2 * sin_a, r1 * cos_a],
                [cy, I * r2 * cos_a, r1 * sin_a],
                [1, 0, 0],
            ]
        )

    if start == PolarStart.IDEAL_POINT:
        # The vertex form rotated by -π/2: columns (c₁, c₂, c₃) become (-c₂, c₁, c₃).
        return Matrix(
            [
                [I * r2 * sin_a, cx, r1 * cos_a],
                [-I * r2 * cos_a, cy, r1 * sin_a],
                [0, 1, 0],
            ]
        )

    raise ValueError("Unsupported PolarStart value")


def parabola_to_polar_matrix(
    parabola: Conic,
    start: PolarStart = PolarStart.VERTEX,
) -> PolarConic:
    """Converts a parabola to a polar conic matrix representation.

    The resulting polar form has the following properties:
    - The vertex and the ideal point are separated by an angular distance of π. The
      endpoints of the latus rectum are halfway between them.
    - Angles are measured at the focus, counterclockwise from the direction of the
      starting point.
    - The curve goes counterclockwise.
    - The point corresponding to angle 0 is determined by the `start` parameter, which
      can be `VERTEX` or `IDEAL_POINT`.

    *Identities*:
    - [antipodal_center](#polar_conic.antipodal_center)(parabola_to_polar_matrix(p)) =
      [parabola_focus](#parabola.parabola_focus)(p) — up to scale

    *Formula*:
    [research/construction/polar_parabola.py](../src/research/construction/polar_parabola.py)
    """
    fx, fy = point_to_xy(parabola_focus(parabola))
    px, py = parabola_focal_param_vector(parabola).flat()

    if start == PolarStart.VERTEX:
        return Matrix(
            [
                [fx + px, -py, fx],
                [fy + py, px, fy],
                [1, 0, 1],
            ]
        )

    if start == PolarStart.IDEAL_POINT:
        # The vertex form rotated by π, which negates the first two columns.
        return Matrix(
            [
                [-fx - px, py, fx],
                [-fy - py, -px, fy],
                [-1, 0, 1],
            ]
        )

    raise ValueError("Unsupported PolarStart value")


def rotate_polar_param(polar_conic: PolarConic, start_angle: Real) -> PolarConic:
    """Shifts the angle origin of a polar conic's parametrization.

    * `P'(θ) = P(θ + start_angle)` for all `θ`
    * `P'` traces the same conic as `P`

    *Formula*:
    [research/transformation/rotate_points_along_polar_conic.py](../src/research/transformation/rotate_points_along_polar_conic.py)
    """
    # Formula:
    #                      ⎡cos(θ+α)⎤       ⎡cos α  -sin α  0⎤   ⎡cos θ⎤
    # P'(θ) = P(θ+α) = P * ⎢sin(θ+α)⎥ = P * ⎢sin α   cos α  0⎥ * ⎢sin θ⎥
    #                      ⎣   1    ⎦       ⎣  0       0    1⎦   ⎣  1  ⎦
    return polar_conic * rotate(start_angle)
