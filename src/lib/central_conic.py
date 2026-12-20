from typing import TYPE_CHECKING

from sympy import Abs, Expr, I, Matrix, cos, sign, sin, sqrt

from lib.conic_direction import (
    ConicNormFactor,
    conjugate_axis_direction,
    conjugate_eigenvalue,
    focal_axis_direction,
    focal_eigenvalue,
    hyperbola_sign,
)
from lib.math import sqrt_complex
from lib.matrix import conic_coefficients, conic_matrix
from lib.point import direction_to_xy, point_to_xy

if TYPE_CHECKING:
    from lib.type_aliases import Complex, Conic, Direction, FinitePoint, Line, Real


def conic_from_foci_and_radius[F: Real | Complex](
    focus1: FinitePoint,
    focus2: FinitePoint,
    primary_radius: F,
) -> Conic[F]:
    """Computes the ellipse or hyperbola with the given focus points and primary radius.

    If the radius (center-vertex distance) is negative, takes its absolute value.

    *Formula*:
    [research/construction/conic_from_foci_and_radius.py](../src/research/construction/conic_from_foci_and_radius.py)
    """
    fx1, fy1 = point_to_xy(focus1)
    fx2, fy2 = point_to_xy(focus2)

    # center
    cx, cy = (fx1 + fx2) / 2, (fy1 + fy2) / 2

    # center -> focus vector
    dx, dy = (fx2 - fx1) / 2, (fy2 - fy1) / 2

    a = dx**2 - primary_radius**2
    b = dx * dy
    c = dy**2 - primary_radius**2
    d = -cx * a - cy * b
    e = -cx * b - cy * c
    f = -cx * d - cy * e + (a * c - b * b)

    return conic_matrix(a, b, c, d, e, f)


def conic_from_center_and_points(
    center: FinitePoint,
    p1: FinitePoint,
    p2: FinitePoint,
    p3: FinitePoint,
) -> Conic:
    """Computes the conic section with the given center and perimeter points.

    May return
     - an ellipse;
     - a hyperbola;
     - a parallel line pair;
     - zero matrix if the solution is ambiguous, which happens when some of the
       (`center`, `pᵢ`, `pⱼ`) triples are collinear.

    *Formula*:
    [research/construction/steiner_ellipse.py](../src/research/construction/steiner_ellipse.py)
    """
    x, y = point_to_xy(center)
    x1, y1 = point_to_xy(p1)
    x2, y2 = point_to_xy(p2)
    x3, y3 = point_to_xy(p3)
    x1, x2, x3 = x1 - x, x2 - x, x3 - x
    y1, y2, y3 = y1 - y, y2 - y, y3 - y
    m = Matrix(
        [
            [x1 * x1, x1 * y1, y1 * y1],
            [x2 * x2, x2 * y2, y2 * y2],
            [x3 * x3, x3 * y3, y3 * y3],
        ],
    )
    m1, m2, m3 = m.copy(), m.copy(), m.copy()
    m1[:, 0] = Matrix([1, 1, 1])
    m2[:, 1] = Matrix([1, 1, 1])
    m3[:, 2] = Matrix([1, 1, 1])
    a = m1.det()
    b = m2.det() / 2
    c = m3.det()
    d = -a * x - b * y
    e = -b * x - c * y
    f = -d * x - e * y - m.det()
    return conic_matrix(a, b, c, d, e, f)


def conic_center(conic: Conic[Complex]) -> Matrix:
    """Computes the center point of a conic.

    Returns the point's coordinates as a 2D column vector, which is real for real
    conics.

    *Formula*:
    [research/conic_properties/conic_center.py](../src/research/conic_properties/conic_center.py)
    """
    x, y, z = conic.col(0).cross(conic.col(1)).flat()
    return Matrix([x / z, y / z])


def _radius(conic: Conic, eigenvalue: Expr) -> Expr:
    """Returns the conic radius along the eigenvector of the given eigenvalue."""
    a, b, c, *_ = conic_coefficients(conic)
    return sqrt(-conic.det() / (eigenvalue * (a * c - b * b)))


def primary_radius(conic: Conic) -> Expr:
    """Computes the center-vertex distance of a conic.

    This corresponds to the semi-major axis length of real ellipses. In case of
    [imaginary ellipses](#conic_classes.is_imaginary_ellipse) however the
    focal axis is the shorter one in terms of absolute value.

    The returned value is:
     - a positive number for ellipses and hyperbolas;
     - infinity for parabolas;
     - an imaginary number for imaginary ellipses;
     - `nan` for ideal point conics;
     - 0 for the other degenerate conics.

    *Identities*:
    - primary_radius = √([linear_eccentricity](#central_conic.linear_eccentricity)² +
      [secondary_radius](#central_conic.secondary_radius)²) — for central conics
    - primary_radius = [linear_eccentricity](#central_conic.linear_eccentricity) /
      [eccentricity](#conic.eccentricity) — for non-circular conics
    - primary_radius = [linear_eccentricity](#central_conic.linear_eccentricity) +
      [focal_length](#conic.focal_length) — for non-degenerate central conics
    - primary_radius = 2 · [secondary_radius](#central_conic.secondary_radius)² /
      [latus_rectum](#conic.latus_rectum) — for non-degenerate central conics
    - primary_radius =
      √([center_directrix_distance](#central_conic.center_directrix_distance) ·
      [linear_eccentricity](#central_conic.linear_eccentricity)) — for non-circular,
      non-degenerate central conics
    - primary_radius =
      [center_directrix_distance](#central_conic.center_directrix_distance) ·
      [eccentricity](#conic.eccentricity) — for non-circular, non-degenerate central
      conics

    *Formula*:
    [research/conic_properties/conic_radii.py](../src/research/conic_properties/conic_radii.py)
    """
    return _radius(conic, focal_eigenvalue(conic))


def secondary_radius(conic: Conic) -> Expr:
    """Computes the semi-conjugate axis length of a conic.

    This corresponds to the semi-minor axis length of real ellipses. In case of
    of imaginary ellipses however the conjugate axis is the longer one in terms
    absolute value. Hyperbolas intersect their conjugate axis at complex points,
    therefore the secondary radius will be a complex number.

    The returned value is:
     - a positive number for ellipses;
     - infinity for parabolas;
     - an imaginary number for hyperbolas and imaginary ellipses;
     - `nan` for ideal point conics;
     - 0 for the other degenerate conics.

    *Identities*:
    - secondary_radius = √([primary_radius](#central_conic.primary_radius)² -
      [linear_eccentricity](#central_conic.linear_eccentricity)²) — for central conics
    - secondary_radius = √([focal_parameter](#conic.focal_parameter) ·
      [linear_eccentricity](#central_conic.linear_eccentricity)) — for non-circular,
      non-degenerate central conics
    - secondary_radius = √([primary_radius](#central_conic.primary_radius) ·
      [latus_rectum](#conic.latus_rectum) / 2) — for non-degenerate central conics

    *Formula*:
    [research/conic_properties/conic_radii.py](../src/research/conic_properties/conic_radii.py)
    """
    return _radius(conic, conjugate_eigenvalue(conic))


def radius_in_direction(
    conic: Conic,
    *,
    direction: Direction | None = None,
    angle: Real | None = None,
) -> Expr:
    """Computes the length of the conic radius in the given direction.

    The radius is the line segment connecting the conic's center and a point on
    it. Its direction can be specified either as
     - a 2D direction vector: `direction=(dx, dy)`;
     - an ideal point on the radius line: `direction=(dx, dy, 0)`;
     - an angle to the horizontal in radians: `angle=pi / 2`.

    *Formula*:
    [research/conic_properties/conic_radius_in_direction.py](../src/research/conic_properties/conic_radius_in_direction.py)
    """
    if (direction is None) == (angle is None):
        raise ValueError("Specify exactly one of angle or direction")

    cos_x, sin_x = None, None

    if direction is not None:
        dx, dy = direction_to_xy(direction)
        cos_x = dx / sqrt(dx**2 + dy**2)
        sin_x = dy / sqrt(dx**2 + dy**2)
    else:
        cos_x = cos(angle)
        sin_x = sin(angle)

    a, b, c, *_ = conic_coefficients(conic)
    det = conic.det()
    disc = b * b - a * c

    return sqrt(det / (disc * (a * cos_x**2 + 2 * b * cos_x * sin_x + c * sin_x**2)))


def linear_eccentricity(conic: Conic) -> Expr:
    """Computes the linear eccentricity of a conic section.

    The linear eccentricity is the distance between the center and a focus
    point.

    Return value by conic type:

    | conic                                                       | value           |
    |-------------------------------------------------------------|-----------------|
    | circle, imaginary circle                                    | 0               |
    | other real/imaginary ellipse, hyperbola                     | positive real ¹ |
    | parabola                                                    | `zoo`           |
    | degenerate [central conic](#conic_classes.is_central_conic) | 0               |
    | other degenerate conic                                      | `nan`           |

    ¹ Real for imaginary ellipses too, as their center and foci are real.

    *Identities*:
    - linear_eccentricity = √([primary_radius](#central_conic.primary_radius)² -
      [secondary_radius](#central_conic.secondary_radius)²) — for central conics
    - linear_eccentricity = [primary_radius](#central_conic.primary_radius) ·
      [eccentricity](#conic.eccentricity)
    - linear_eccentricity = [secondary_radius](#central_conic.secondary_radius)² /
      [focal_parameter](#conic.focal_parameter) — for non-degenerate central conics
    - linear_eccentricity = [primary_radius](#central_conic.primary_radius) -
      [focal_length](#conic.focal_length) — for non-degenerate central conics
    - linear_eccentricity = [primary_radius](#central_conic.primary_radius)² /
      [center_directrix_distance](#central_conic.center_directrix_distance) — for
      non-degenerate central conics
    - linear_eccentricity =
      [center_directrix_distance](#central_conic.center_directrix_distance) -
      [focal_parameter](#conic.focal_parameter) — for non-circular, non-degenerate
      central conics

    *Related research*:
    [research/conic_properties/linear_eccentricity.py](../src/research/conic_properties/linear_eccentricity.py)
    """
    a, b, c, *_ = conic_coefficients(conic)
    eigenvalue_diff = sqrt((a - c) ** 2 + 4 * b**2)
    return sqrt(Abs(conic.det()) * eigenvalue_diff) / Abs(a * c - b * b)


def center_directrix_distance(conic: Conic) -> Expr:
    """Computes the signed distance from a conic's center to a directrix.

    Return value by conic type:

    | conic                                   | distance        |
    |-----------------------------------------|-----------------|
    | ellipse, hyperbola                      | positive real   |
    | circle, imaginary circle                | `zoo` ¹         |
    | other imaginary ellipse                 | negative real ² |
    | parabola                                | `zoo`           |
    | point conic (except zero-radius circle) | 0               |
    | crossing line pair                      | 0               |
    | other degenerate conic                  | `nan`           |

    ¹ The directrix is the ideal line.<br>
    ² The directrix and the corresponding focus lie on opposite sides of the center.

    *Sign*: positive when the directrix lies on the same side of the center as the
    corresponding focus.

    *Identities*:
    - center_directrix_distance = [primary_radius](#central_conic.primary_radius)² /
      [linear_eccentricity](#central_conic.linear_eccentricity) — for non-degenerate
      central conics
    - center_directrix_distance = [primary_radius](#central_conic.primary_radius) /
      [eccentricity](#conic.eccentricity) — for non-degenerate central conics
    - center_directrix_distance =
      [linear_eccentricity](#central_conic.linear_eccentricity) +
      [focal_parameter](#conic.focal_parameter) — for non-degenerate central conics

    *Formula*:
    [research/conic_properties/center_directrix_distance.py](../src/research/conic_properties/center_directrix_distance.py)
    """
    a, b, c, *_ = conic_coefficients(conic)
    s = sqrt((a - c) ** 2 + 4 * b**2)
    return (
        -hyperbola_sign(conic)
        * ConicNormFactor(conic)
        * sqrt(Abs(conic.det()))
        / (sqrt(s) * focal_eigenvalue(conic))
    )


def center_to_focus_vector(conic: Conic) -> Matrix:
    """Returns the 2D vector from a conic's center to one of its foci.

    The opposite vector points to the other focus.

    Result by conic type:

    - Ellipses and hyperbolas: a real vector pointing in the
      [focal axis direction](#conic_direction.focal_axis_direction), like
      [center_to_vertex_vector](#central_conic.center_to_vertex_vector).
      Circles yield `[0, 0]ᵀ`.
    - [Imaginary ellipses](#conic_classes.is_imaginary_ellipse): a real vector,
      since their center and foci are real. It points in the focal axis direction,
      parallel to the [primary radius](#central_conic.primary_radius), which for
      imaginary ellipses is the semi-axis with the smaller absolute value.
      Imaginary circles yield `[0, 0]ᵀ`.
    - Degenerate [central conics](#conic_classes.is_central_conic), i.e.
      finite point conics and line pairs crossing at a finite point: `[0, 0]ᵀ`.
    - Conics without a finite center: the vector has infinite or `nan` elements.
    """
    x, y = direction_to_xy(focal_axis_direction(conic))

    # Center-to-focus vector = [x, y] / √(x² + y²) * linear eccentricity
    # The √(x² + y²) = ∜((a-c)² + 4b²) factor vanishes.
    a, b, c, *_ = conic_coefficients(conic)
    return Matrix([x, y]) * sqrt(Abs(conic.det())) / Abs(a * c - b * b)


def central_conic_foci(conic: Conic) -> tuple[Matrix, Matrix]:
    """Computes the focus points of a central conic.

    Returns a pair of 2D vectors. For ellipses and hyperbolas, the `i`th focus lies
    on the same side of the center as the `i`th vertex returned by
    [central_conic_vertices](#central_conic.central_conic_vertices).
    """
    center = conic_center(conic)
    cfv = center_to_focus_vector(conic)
    return (center + cfv, center - cfv)


def central_conic_directrices(conic: Conic) -> tuple[Line, Line]:
    """Computes the directrices of a central conic.

    The `i`th directrix belongs to the `i`th focus returned by
    [central_conic_foci](#central_conic.central_conic_foci). For non-degenerate
    conics, it's the focus's [polar line](#conic.polar_line) up to scale.

    This function is only meaningful for central conics. For parabolas, use
    [parabola_directrix](#parabola.parabola_directrix) instead, or
    [directrices](#conic.directrices) for any conic.

    Result by conic type:

    | conic                                                | result             |
    |------------------------------------------------------|--------------------|
    | hyperbola, ellipse (not circle)                      | directrices        |
    | imaginary ellipse (not circle)                       | directrices (real) |
    | circle, imaginary circle                             | 2x ideal line      |
    | zero-radius circle                                   | 2x `[0, 0, 0]ᵀ`    |
    | other finite point conic, crossing lines             | 2x conjugate axis  |
    | [non-central conic](#conic_classes.is_central_conic) | 2x `[0, 0, 0]ᵀ`    |

    *Sign*: each directrix's [normal vector](#line.line_normal) points in the
    direction from its focus to the center. Hence an ellipse lies on the
    [positive side](#distance.point_line_distance) of both directrices, and each
    hyperbola branch on the negative side of its own directrix. The orientation of
    coinciding directrices is unspecified.

    *Identities* for all central conics:
    - [point_line_distance](#distance.point_line_distance)(center, directrixᵢ) =
      [center_directrix_distance](#central_conic.center_directrix_distance)(conic)
    - [point_line_distance](#distance.point_line_distance)(focusᵢ, directrixᵢ) =
      [focal_parameter](#conic.focal_parameter)(conic)

    *Formula*:
    [research/conic_properties/focus_directrix_eccentricity.py](../src/research/conic_properties/focus_directrix_eccentricity.py)
    """
    a, b, c, d, e, _ = conic_coefficients(conic)
    norm_sign = ConicNormFactor(conic)
    # [x, y] points in the focal axis direction. Its length matters, therefore not
    # using focal_axis_direction().
    x, y = sqrt_complex(norm_sign * (a - c + 2 * I * b))
    # λ: the larger eigenvalue of norm_sign·[[a, b], [b, c]] (see the identities of
    # focal_eigenvalue)
    eigenvalue = norm_sign * focal_eigenvalue(conic)
    # The line [λ·x, λ·y, center_term] passes through the center.
    center_term = norm_sign * (d * x + e * y)
    # Adding the offset moves it to the first focus's side, subtracting it to the
    # second's (beyond the center for imaginary ellipses).
    offset = sign(a * c - b * b) * sqrt(Abs(conic.det()))
    # The normals are ∓λ²·[x, y], pointing in the focus-to-center direction, so
    # that the signed distances match center_directrix_distance and focal_parameter.
    return (
        -eigenvalue * Matrix([eigenvalue * x, eigenvalue * y, center_term + offset]),
        eigenvalue * Matrix([eigenvalue * x, eigenvalue * y, center_term - offset]),
    )


def center_to_vertex_vector(conic: Conic) -> Matrix:
    """Vector from the center of a conic to one of its vertices.

    The negated vector points to the opposite vertex.

    Returns a 2D column vector.

    Result by conic type:

    | conic                                | vector                                |
    |--------------------------------------|---------------------------------------|
    | non-circular ellipse                 | real; angle to x-axis ∈ `(−π/2, π/2]` |
    | non-circular imaginary ellipse       | purely imaginary                      |
    | real or imaginary circle             | `[nan, nan]ᵀ`                         |
    | hyperbola                            | real; angle to x-axis ∈ `(−π/2, π/2]` |
    | parabola                             | infinite or `nan` components          |
    | zero-radius circle                   | `[nan, nan]ᵀ`                         |
    | other finite point conic             | `[0, 0]ᵀ`                             |
    | line pair crossing at a finite point | `[0, 0]ᵀ`                             |
    | other degenerate conic               | `[nan, nan]ᵀ`                         |
    """
    x, y = direction_to_xy(focal_axis_direction(conic))
    return Matrix([x, y]) * primary_radius(conic) / sqrt(x**2 + y**2)


def central_conic_vertices(conic: Conic) -> tuple[Matrix, Matrix]:
    """Computes the vertices of a central conic.

    Returns a pair of 2D column vectors.

    Result by conic type:

    | conic                                | vertices                           |
    |--------------------------------------|------------------------------------|
    | non-circular ellipse                 | real                               |
    | non-circular imaginary ellipse       | complex: center ± imaginary vector |
    | real or imaginary circle             | `[nan, nan]ᵀ`, twice               |
    | hyperbola                            | real                               |
    | parabola                             | `[nan, nan]ᵀ`, twice               |
    | zero-radius circle                   | `[nan, nan]ᵀ`, twice               |
    | other finite point conic             | the center, twice                  |
    | line pair crossing at a finite point | the center, twice                  |
    | other degenerate conic               | `[nan, nan]ᵀ`, twice               |
    """
    center = conic_center(conic)
    cvv = center_to_vertex_vector(conic)
    return (center + cvv, center - cvv)


def center_to_covertex_vector(conic: Conic) -> Matrix:
    """Vector from the center of a conic to one of its covertices.

    The negated vector points to the opposite covertex.

    Returns a 2D column vector.

    Result by conic type:

    | conic                                | vector                           |
    |--------------------------------------|----------------------------------|
    | non-circular ellipse                 | real; angle to x-axis ∈ `(0, π]` |
    | non-circular imaginary ellipse       | purely imaginary                 |
    | real or imaginary circle             | `[nan, nan]ᵀ`                    |
    | hyperbola                            | purely imaginary                 |
    | parabola                             | infinite or `nan` components     |
    | zero-radius circle                   | `[nan, nan]ᵀ`                    |
    | other finite point conic             | `[0, 0]ᵀ`                        |
    | line pair crossing at a finite point | `[0, 0]ᵀ`                        |
    | other degenerate conic               | `[nan, nan]ᵀ`                    |
    """
    x, y = direction_to_xy(conjugate_axis_direction(conic))
    return Matrix([x, y]) * secondary_radius(conic) / sqrt(x**2 + y**2)


def central_conic_covertices(conic: Conic) -> tuple[Matrix, Matrix]:
    """Computes the covertices of a central conic.

    The covertices are the endpoints of the minor axis of an ellipse. For
    hyperbolas, they are complex points.

    Returns a pair of 2D column vectors.

    Result by conic type:

    | conic                                | covertices                         |
    |--------------------------------------|------------------------------------|
    | non-circular ellipse                 | real                               |
    | non-circular imaginary ellipse       | complex: center ± imaginary vector |
    | real or imaginary circle             | `[nan, nan]ᵀ`, twice               |
    | hyperbola                            | complex: center ± imaginary vector |
    | parabola                             | `[nan, nan]ᵀ`, twice               |
    | zero-radius circle                   | `[nan, nan]ᵀ`, twice               |
    | other finite point conic             | the center, twice                  |
    | line pair crossing at a finite point | the center, twice                  |
    | other degenerate conic               | `[nan, nan]ᵀ`, twice               |
    """
    center = conic_center(conic)
    ccv = center_to_covertex_vector(conic)
    return (center + ccv, center - ccv)


def shrink_conic_to_zero(conic: Conic) -> Conic:
    """Scales a conic section from its center with a factor of zero.

    Turns hyperbolas to line pair conics consisting of their asymptotes, and
    ellipses to point conics.

    This transformation is only meaningful for
    [central conics](#conic_classes.is_central_conic): for other
    conic types the result matrix will have infinite or `nan` elements.

    *Formula*:
    [research/transformation/scale_conic_from_center.py](../src/research/transformation/scale_conic_from_center.py)
    """
    a, b, c, *_ = conic_coefficients(conic)
    return conic - Matrix.diag([0, 0, conic.det() / (a * c - b * b)])
