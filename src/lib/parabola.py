from typing import TYPE_CHECKING

from sympy import Expr, Matrix, MatrixBase, sqrt

from lib.conic_classes import is_parabola
from lib.matrix import conic_coefficients
from lib.point import ideal_point, point_to_vec3, point_to_xy

if TYPE_CHECKING:
    from lib.type_aliases import Complex, Conic, Line, Point, PointVector


def parabolas_through_points(
    p1: Point[Complex],
    p2: Point[Complex],
    p3: Point[Complex],
    p4: Point[Complex],
) -> tuple[Conic[Complex], Conic[Complex]]:
    """Computes the two parabolas that go through four points.

    Same as [conics_from_points_and_tangent](#conic.conics_from_points_and_tangent) with
    the ideal line as the tangent, but simpler to evaluate.

    Result for real, distinct points. The quadrilaterals are the ones the points are
    vertices of, in any order. The sign is that of
    `z₁z₂z₃z₄·[p₁ p₂ p₃][p₁ p₂ p₄][p₁ p₃ p₄][p₂ p₃ p₄]`, where `zᵢ` is the last
    coordinate of `pᵢ` and `[pᵢ pⱼ pₖ]` is the determinant of three points.

    | sign | points                                  | result                          |
    |------|-----------------------------------------|---------------------------------|
    | +    | convex quadrilateral, no parallel sides | real parabolas                  |
    | +    | trapezoid, not a parallelogram          | a parabola + the parallel sides |
    | +    | parallelogram                           | the pairs of parallel sides     |
    | -    | concave quadrilateral                   | complex conjugate parabolas ¹   |
    | 0    | three collinear, no ideal point         | 2x same line pair ²             |
    | 0    | three collinear, one of them ideal      | 2x same line pair ² ⁴           |
    | 0    | three collinear, the fourth ideal       | 2x same line pair ³             |
    | 0    | one ideal, no three collinear           | 2x same parabola                |
    | 0    | two ideal, any collinearity             | 2x same line pair ³ ⁴           |
    | 0    | three ideal                             | zero matrices                   |
    | 0    | four collinear                          | zero matrices                   |

    ¹ See [is_complex_parabola](#conic_classes.is_complex_parabola).<br>
    ² The line through the three collinear points and its parallel through the fourth
    point.<br>
    ³ The line through the finite points and the ideal line.<br>
    ⁴ Depending on the order of the points, one of them may be a zero matrix.

    Two coincident points result in zero matrices.
    """
    p1, p2, p3, p4 = [point_to_vec3(p) for p in [p1, p2, p3, p4]]
    # Same pencil of conics as in conic_through_points.
    g1 = p1.cross(p2)
    g2 = p3.cross(p4)
    h1 = p1.cross(p4)
    h2 = p2.cross(p3)
    g = g1 * g2.T + g2 * g1.T
    h = h1 * h2.T + h2 * h1.T
    # m, n, u, v of conics_from_points_and_tangent for the ideal line.
    z1, z2, z3, z4 = p1[2], p2[2], p3[2], p4[2]
    det123 = g1.dot(p3)
    det124 = g1.dot(p4)
    det134 = g2.dot(p1)
    det234 = g2.dot(p2)
    sqrt_m = sqrt(-det124 * det234 * z1 * z3)
    sqrt_n = sqrt(-det123 * det134 * z2 * z4)
    u = det124 * z3 - det123 * z4
    v = det124 * z3 - det134 * z2
    return (
        g * (sqrt_m + sqrt_n) ** 2 + h * u**2,
        g * v**2 + h * (sqrt_m + sqrt_n) ** 2,
    )


def _parabola_directrix_from_adjugate(parabola_adjugate: MatrixBase) -> Line:
    """Computes the directrix of a parabola represented as the adjugate of a conic
    matrix. See [parabola_directrix](#parabola.parabola_directrix) for the details.
    """
    a, _, c, d, e, f = conic_coefficients(parabola_adjugate)
    if f.is_zero is False:
        raise ValueError("Central conics are not supported")
    return Matrix([d, e, (a + c) / -2])


def parabola_directrix(parabola: Conic) -> Line:
    """Computes the directrix of a parabola.

    For ellipses and hyperbolas, use
    [central_conic_directrices](#central_conic.central_conic_directrices) instead.

    Result by conic type:

    | conic                                            | result                       |
    |--------------------------------------------------|------------------------------|
    | parabola                                         | directrix                    |
    | [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
    | non-coincident parallel lines                    | ideal line                   |
    | finite ∪ ideal line                              | ideal line                   |
    | ideal point conic                                | ideal line                   |
    | coincident lines                                 | `[0, 0, 0]ᵀ`                 |
    | zero matrix                                      | `[0, 0, 0]ᵀ`                 |

    ¹ Central conics have two directrices. The formula would yield neither, only a line
      with no geometric meaning. To avoid returning it, the function raises an error
      whenever SymPy can prove that the conic is central.

    *Sign*: the [normal vector](#line.line_normal) points toward the focus, so the
    parabola lies on the [positive side](#distance.point_line_distance) of the
    directrix.

    *Formula*:
    [research/conic_properties/focus_directrix_eccentricity.py](../src/research/conic_properties/focus_directrix_eccentricity.py)
    """
    return _parabola_directrix_from_adjugate(parabola.adjugate())


def _parabola_focus_from_adjugate(parabola_adjugate: MatrixBase) -> PointVector:
    """Computes the focus of a parabola represented as the adjugate of a conic matrix.
    See [parabola_focus](#parabola.parabola_focus) for the details.
    """
    a, _, c, d, e, f = conic_coefficients(parabola_adjugate)
    if f.is_zero is False:
        raise ValueError("Central conics are not supported")
    return parabola_adjugate * Matrix([d, e, -(a + c) / 2])


def parabola_focus(parabola: Conic) -> PointVector:
    """Computes the focus of a parabola.

    For ellipses and hyperbolas, use
    [central_conic_foci](#central_conic.central_conic_foci) instead.

    Result by conic type:

    | conic                                            | result                       |
    |--------------------------------------------------|------------------------------|
    | parabola                                         | focus                        |
    | [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
    | degenerate non-central conic                     | `[0, 0, 0]ᵀ`                 |

    ¹ Central conics have two foci. The formula would yield neither, only a point with
      no geometric meaning. To avoid returning it, the function raises an error whenever
      SymPy can prove that the conic is central.

    *Formula*:
    [research/conic_properties/focus_directrix_eccentricity.py](../src/research/conic_properties/focus_directrix_eccentricity.py)
    """
    return _parabola_focus_from_adjugate(parabola.adjugate())


def parabola_vertex(parabola: Conic) -> Matrix:
    """Computes the parabola's vertex.

    Returns the point's coordinates as a 2D column vector.

    *Formula*:
    [research/conic_properties/parabola_vertex.py](../src/research/conic_properties/parabola_vertex.py)
    """
    a, b, c, d, e, _ = conic_coefficients(parabola)
    focus_x, focus_y = point_to_xy(parabola_focus(parabola))
    vertex_x = focus_x - (b * e - c * d) / (2 * (a + c) ** 2)
    vertex_y = focus_y - (b * d - a * e) / (2 * (a + c) ** 2)
    return Matrix([vertex_x, vertex_y])


def parabola_direction(parabola: Conic) -> PointVector:
    """Computes the direction of a parabola modulo 2π.

    Unlike [focal_axis_direction](#conic_direction.focal_axis_direction), which
    determines the direction only modulo π, this function resolves the full orientation.

    Returns the ideal point representing the parabola’s direction. This point coincides
    with both the ideal point lying on the parabola and its
    [projective_conic_center](#conic.projective_conic_center).
    """
    if is_parabola(parabola) is False:
        raise ValueError("Not a parabola")
    x, y, _ = parabola.row(0).cross(parabola.row(1)).flat()
    return ideal_point(x, y)


def parabola_axis(parabola: Conic) -> Line:
    """Computes a parabola's focal axis line.

    It's the polar line corresponding to the ideal point on the directrix.

    For ellipses and hyperbolas, use [focal_axis](#conic.focal_axis) instead.

    Result by conic type:

    | conic                                            | result                       |
    |--------------------------------------------------|------------------------------|
    | parabola                                         | focal axis                   |
    | [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
    | degenerate non-central conic                     | `[0, 0, 0]ᵀ`                 |

    ¹ The formula would yield a line with no geometric meaning instead of the focal
      axis. To avoid returning it, the function raises an error whenever SymPy can prove
      that the conic is central.
    """
    x, y, block_det = parabola.row(0).cross(parabola.row(1)).flat()
    if block_det.is_zero is False:
        raise ValueError("Central conics are not supported")
    return parabola * Matrix([-y, x, 0])


def parabola_focal_parameter(parabola: Conic) -> Expr:
    """Computes the parabola's focus-directrix distance.

    Simplified, branch-free version of [focal_parameter](#conic.focal_parameter) for
    parabolas. Use the general function for ellipses and hyperbolas.

    Result by conic type:

    | conic                                            | result                       |
    |--------------------------------------------------|------------------------------|
    | parabola                                         | focal parameter              |
    | [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
    | parallel or coincident finite lines              | 0                            |
    | ideal point conic                                | 0                            |
    | conic containing the ideal line                  | `nan`                        |

    ¹ The formula would yield a value with no geometric meaning. To avoid returning it,
      the function raises an error whenever SymPy can prove that the conic is central.

    *Identities*:
    - parabola_focal_parameter = 2 ·
      [parabola_focal_length](#parabola.parabola_focal_length)
    - parabola_focal_parameter =
      [parabola_latus_rectum](#parabola.parabola_latus_rectum) / 2

    *Formula*:
    [research/conic_properties/focal_parameter.py](../src/research/conic_properties/focal_parameter.py)
    """
    a, b, c, *_ = conic_coefficients(parabola)
    if (a * c - b * b).is_zero is False:
        raise ValueError("Central conics are not supported")
    return sqrt(-parabola.det() / (a + c) ** 3)


def parabola_focal_param_vector(parabola: Conic) -> Matrix:
    """Computes the vector from the parabola's focus to its directrix, perpendicular to
    the directrix.

    Returns a 2D column vector.

    Result by conic type:

    | conic                                            | result                       |
    |--------------------------------------------------|------------------------------|
    | parabola                                         | focus → directrix vector     |
    | [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
    | parallel or coincident finite lines              | `[0, 0]ᵀ`                    |
    | ideal point conic                                | `[0, 0]ᵀ`                    |
    | conic containing the ideal line                  | `[nan, nan]ᵀ`                |

    ¹ The formula would yield a vector with no geometric meaning. To avoid returning it,
      the function raises an error whenever SymPy can prove that the conic is central.

    *Formula*:
    [research/conic_properties/parabola_focal_param_vector.py](../src/research/conic_properties/parabola_focal_param_vector.py)
    """
    a, b, c, d, e, _ = conic_coefficients(parabola)
    if (a * c - b * b).is_zero is False:
        raise ValueError("Central conics are not supported")
    return Matrix([c * d - b * e, a * e - b * d]) / (a + c) ** 2


def parabola_focal_length(parabola: Conic) -> Expr:
    """Computes the parabola's focal length, i.e. the distance between its focus and
    vertex. Also known as the periapsis distance.

    Simplified, branch-free version of [focal_length](#conic.focal_length) for
    parabolas. Use the general function for ellipses and hyperbolas.

    Result by conic type:

    | conic                                            | result                       |
    |--------------------------------------------------|------------------------------|
    | parabola                                         | focal length                 |
    | [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
    | parallel or coincident finite lines              | 0                            |
    | ideal point conic                                | 0                            |
    | conic containing the ideal line                  | `nan`                        |

    ¹ The formula would yield a value with no geometric meaning. To avoid returning it,
      the function raises an error whenever SymPy can prove that the conic is central.

    *Identities*:
    - parabola_focal_length =
      [parabola_focal_parameter](#parabola.parabola_focal_parameter) / 2<br>
      (proof: focal length / (focal parameter - focal length) = eccentricity = 1)
    - parabola_focal_length =
      [parabola_latus_rectum](#parabola.parabola_latus_rectum) / 4
    """
    return parabola_focal_parameter(parabola) / 2


def parabola_latus_rectum(parabola: Conic) -> Expr:
    """Computes the length of the parabola's chord through the focus, parallel to the
    directrix.

    Simplified, branch-free version of [latus_rectum](#conic.latus_rectum) for
    parabolas. Use the general function for ellipses and hyperbolas.

    Result by conic type:

    | conic                                            | result                       |
    |--------------------------------------------------|------------------------------|
    | parabola                                         | latus rectum                 |
    | [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
    | parallel or coincident finite lines              | 0                            |
    | ideal point conic                                | 0                            |
    | conic containing the ideal line                  | `nan`                        |

    ¹ The formula would yield a value with no geometric meaning. To avoid returning it,
      the function raises an error whenever SymPy can prove that the conic is central.

    *Identities*:
    - parabola_latus_rectum = 2 ·
      [parabola_focal_parameter](#parabola.parabola_focal_parameter)<br>
      (proof: semi-latus rectum / focal parameter = eccentricity = 1)
    - parabola_latus_rectum = 4 ·
      [parabola_focal_length](#parabola.parabola_focal_length)

    *Formula*:
    [research/conic_properties/latus_rectum.py](../src/research/conic_properties/latus_rectum.py)
    """
    return 2 * parabola_focal_parameter(parabola)
