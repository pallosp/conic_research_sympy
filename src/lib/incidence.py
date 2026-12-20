from itertools import product
from typing import TYPE_CHECKING

from sympy import Expr, Matrix, MatrixBase, MatrixExpr, expand
from sympy.core.logic import fuzzy_and, fuzzy_not

from lib.conic_direction import ConicNormFactor
from lib.matrix import is_full_rank, quadratic_form, skew_matrix
from lib.point import point_to_vec3

if TYPE_CHECKING:
    from collections.abc import Sequence

    from lib.type_aliases import (
        Complex,
        Conic,
        Line,
        Point,
        PolarConic,
        Simplifier,
    )


def line_contains_point(
    line: Line[Complex] | MatrixExpr,
    point: Point[Complex] | MatrixExpr,
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Tells whether `point` is on `line`.

    Takes an optional `simplifier` callback that simplifies the incidence
    polynomial before it gets compared to zero. Returns `None` if the result is
    undecidable.
    """
    # SymPy's stubs type MatrixExpr products as Expr (fix upstream).
    incidence = (line.T * point_to_vec3(point))[0, 0]  # pyright: ignore[reportIndexIssue]
    return simplifier(incidence).is_zero


def conic_contains_point(
    conic: Conic[Complex] | MatrixExpr,
    point: Point[Complex] | MatrixExpr,
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Checks if a point lies on a conic.

    Takes an optional `simplifier` callback that simplifies the incidence
    polynomial before it gets compared to zero. Returns `None` if the result is
    undecidable.
    """
    return simplifier(quadratic_form(conic, point_to_vec3(point))).is_zero


def conic_contains_line(
    conic: Conic[Complex],
    line: Line[Complex],
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Checks if a line lies on a conic.

    Takes an optional `simplifier` callback that simplifies the elements of the
    containment matrix before it gets compared to zero. Returns `None` if the
    result is undecidable.

    *Formula*:
    [research/incidence/conic_line_containment.py](../src/research/incidence/conic_line_containment.py)
    """
    skew = skew_matrix(line)
    return (skew * conic * skew).applyfunc(simplifier).is_zero_matrix


def is_tangent(
    conic: Conic[Complex],
    line: Line[Complex] | MatrixExpr,
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Tells whether a line is tangent to a conic, i.e. it intersects the conic
    at two coinciding points.

    Special cases:
    - Line pair conics: lines through the intersection of the pair are
      tangent, including the lines of the pair.
    - Double line conics: every line is tangent.
    - Ideal line: tangent iff the conic is not
      [central](#conic_classes.is_central_conic), e.g. parabolas, parallel
      line pairs, and line pairs containing the ideal line.

    Takes an optional `simplifier` callback that simplifies the tangency
    polynomial before it gets compared to zero. Returns `None` if the result is
    undecidable.

    *Formula*: `lᵀ·adj(C)·l = 0`, i.e. the line is on the dual conic.
    """
    return simplifier(quadratic_form(conic.adjugate(), line)).is_zero


def is_inside(
    conic: Conic,
    point: Point,
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Tells whether a point is inside a conic.

    For non-degenerate conics, a point is inside iff no real tangent of the conic
    passes through it.

    | conic                                 | inside points                       |
    |---------------------------------------|-------------------------------------|
    | ellipse, parabola, hyperbola          | points within the curve             |
    | imaginary ellipse                     | all points                          |
    | parallel lines                        | points between the lines            |
    | crossing lines, finite ∪ ideal line   | points where the conic equation > 0 |
    | point conic, double line, zero matrix | none                                |

    Points on the conic are neither inside nor [outside](#incidence.is_outside).

    Assumes a real conic matrix and real point coordinates. Takes an optional
    `simplifier` callback that simplifies the sign polynomial before its sign is
    determined. Returns `None` if undecidable.

    *Formula*: `pointᵀ·(ConicNormFactor(conic)·conic)·point > 0`<br>
    *Proof for non-degenerate conics*:
    [research/incidence/point_inside_conic.py](../src/research/incidence/point_inside_conic.py)
    """
    sign = ConicNormFactor(conic, simplifier=simplifier)
    return (sign * simplifier(quadratic_form(conic, point_to_vec3(point)))).is_positive


def is_outside(
    conic: Conic,
    point: Point,
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Tells whether a point is outside a conic.

    For non-degenerate conics, a point is outside iff two different real
    tangents of the conic pass through it.

    | conic                               | outside points                      |
    |-------------------------------------|-------------------------------------|
    | ellipse, parabola, hyperbola        | points outside the curve ¹          |
    | imaginary ellipse                   | none                                |
    | parallel lines                      | points outside the strip            |
    | crossing lines, finite ∪ ideal line | points where the conic equation < 0 |
    | point conic, double line            | all points except the conic itself  |
    | zero matrix                         | none                                |

    ¹ For hyperbolas: the points between the branches, including the center.

    Points on the conic are neither [inside](#incidence.is_inside) nor
    outside.

    Assumes a real conic matrix and real point coordinates. Takes an optional
    `simplifier` callback that simplifies the sign polynomial before its sign is
    determined. Returns `None` if undecidable.

    *Formula*: `pointᵀ·(ConicNormFactor(conic)·conic)·point < 0`<br>
    *Proof for non-degenerate conics*:
    [research/incidence/point_inside_conic.py](../src/research/incidence/point_inside_conic.py)
    """
    sign = ConicNormFactor(conic, simplifier=simplifier)
    return (sign * simplifier(quadratic_form(conic, point_to_vec3(point)))).is_negative


def polar_conic_contains_point(
    polar_conic: PolarConic,
    point: Point,
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Checks if a point lies on a conic that is specified in polar form.

    Takes an optional `simplifier` callback that simplifies the incidence
    polynomial before it gets compared to zero. Returns `None` if the result is
    undecidable.

    *Formula*:
    [research/incidence/polar_conic_point_incidence.py](../src/research/incidence/polar_conic_point_incidence.py)
    """
    return simplifier(_polar_quadratic_form(polar_conic, point)).is_zero


def is_inside_polar_conic(
    polar_conic: PolarConic,
    point: Point,
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Tells whether a point is [inside](#incidence.is_inside) a conic that is
    specified in polar form.

    The point is inside iff its preimage under the polar matrix is inside the
    unit circle. Degenerate polar conics, i.e. ones with a singular matrix,
    have no inside points.

    Assumes a real polar matrix and a real point. Takes an optional
    `simplifier` callback that simplifies the sign polynomial before its sign
    is determined. Returns `None` if undecidable.

    *Formula*: `det(polar_conic) ≠ 0` and `w² > u² + v²`, where
    `[u, v, w]ᵀ = adj(polar_conic)·point` is the point's preimage under the
    polar matrix, up to scale.<br>
    *Proof*:
    [research/incidence/point_inside_polar_conic.py](../src/research/incidence/point_inside_polar_conic.py)
    """
    return fuzzy_and(
        [
            simplifier(polar_conic.det()).is_nonzero,
            simplifier(_polar_quadratic_form(polar_conic, point)).is_positive,
        ],
    )


def is_outside_polar_conic(
    polar_conic: PolarConic,
    point: Point,
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Tells whether a point is [outside](#incidence.is_outside) a conic that
    is specified in polar form.

    The point is outside iff its preimage under the polar matrix is outside the
    unit circle. Degenerate polar conics, i.e. ones with a singular matrix,
    have no outside points.

    Assumes a real polar matrix and a real point. Takes an optional
    `simplifier` callback that simplifies the sign polynomial before its sign
    is determined. Returns `None` if undecidable.

    *Formula*: `det(polar_conic) ≠ 0` and `w² < u² + v²`, where
    `[u, v, w]ᵀ = adj(polar_conic)·point` is the point's preimage under the
    polar matrix, up to scale.<br>
    *Proof*:
    [research/incidence/point_inside_polar_conic.py](../src/research/incidence/point_inside_polar_conic.py)
    """
    return fuzzy_and(
        [
            simplifier(polar_conic.det()).is_nonzero,
            simplifier(_polar_quadratic_form(polar_conic, point)).is_negative,
        ],
    )


def _polar_quadratic_form(polar_conic: PolarConic, point: Point) -> Expr:
    """The unit circle's quadratic form at the point's preimage under the polar
    matrix, i.e. the point's quadratic form for the conic in quadratic form.
    """
    u, v, w = (polar_conic.adjugate() * point_to_vec3(point)).flat()
    return w * w - u * u - v * v


def are_collinear(
    points: Sequence[Point[Complex]],
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Tells whether n points are collinear.

    Takes an optional `simplifier` callback that simplifies the collinearity
    polynomial before it gets compared to zero. Returns `None` if undecidable.
    """
    if len(points) <= 2:
        return True
    # Convert the points to homogenous coordinates, and treat them as lines.
    lines = [point_to_vec3(p) for p in points]
    return are_concurrent(lines, simplifier=simplifier)


def are_concurrent(
    lines: Sequence[Line[Complex]],
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Tells whether n lines are concurrent, i.e. go through the same point.

    Takes an optional callback that simplifies the concurrence polynomial
    before it gets compared to zero. Returns `None` if undecidable.

    Leverages the projective point-line duality, and uses the collinearity
    formula described at
    <https://en.wikipedia.org/wiki/Incidence_(geometry)#Collinearity>
    """
    if len(lines) <= 2:
        return True
    lines_as_matrix = MatrixBase.hstack(*lines)
    return fuzzy_not(is_full_rank(lines_as_matrix, simplifier=simplifier))


def are_on_same_conic(
    points: Sequence[Point[Complex]],
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Tells whether up to 6 points lie on the same conic section.

    Takes an optional `simplifier` callback that simplifies the incidence
    polynomial before it gets compared to zero. Returns `None` if undecidable.

    *Formula*: Jürgen Richter-Gebert, Perspectives on Projective Geometry,
    section 10.2 (Conics and Cross-Ratios)

    *Research*:
    [research/incidence/conconicity.py](../src/research/incidence/conconicity.py)
    """
    if len(points) < 6:
        return True
    if len(points) > 6:
        raise NotImplementedError
    p1, p2, p3, p4, p5, p6 = [point_to_vec3(p) for p in points]
    d = [
        MatrixBase.hstack(p, q, r).det()
        for p, q, r in product([p1, p2], [p3, p4], [p5, p6])
    ]
    incidence_poly = d[0] * d[3] * d[5] * d[6] - d[1] * d[2] * d[4] * d[7]
    return simplifier(incidence_poly).is_zero


def are_cocircular(
    points: Sequence[Point[Complex]],
    *,
    simplifier: Simplifier = expand,
) -> bool | None:
    """Tells whether n points lie on the same circle.

    Note that four collinear points, as well as three collinear points and an
    arbitrary ideal point are also considered cocircular.

    Takes an optional `simplifier` callback that simplifies the cocircularity
    determinant before it gets compared to zero. Returns `None` if undecidable.

    *Formula*: [Measuring cocircularity in a point set](
    https://upcommons.upc.edu/entities/publication/2001f976-4a50-4415-a706-79bbb2ca40bc)<br>
    *Own research*:
    [research/incidence/cocircularity.py](../src/research/incidence/cocircularity.py)
    """
    if len(points) < 4:
        return True

    cc_matrix_elements = []
    for p in points:
        x, y, z = point_to_vec3(p).flat()
        cc_matrix_elements.append([x * z, y * z, x**2 + y**2, z**2])

    cocircularity_matrix = Matrix(cc_matrix_elements)

    return fuzzy_not(is_full_rank(cocircularity_matrix, simplifier=simplifier))
