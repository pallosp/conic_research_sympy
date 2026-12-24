from typing import TYPE_CHECKING, overload

from sympy import (
    Abs,
    Expr,
    KroneckerDelta,
    Matrix,
    MatrixExpr,
    Poly,
    Rational,
    Symbol,
    abc,
    diag,
    sign,
    sqrt,
)

from lib.conic_direction import (
    ConicNormFactor,
    conjugate_eigenvalue,
    focal_axis_direction,
    hyperbola_sign,
)
from lib.matrix import (
    conic_coefficients,
    outer_product_root,
    pivot_column_and_row,
    quadratic_form,
    skew_matrix,
)
from lib.point import direction_to_xy, point_to_vec3, point_to_xy

if TYPE_CHECKING:
    from lib.type_aliases import (
        Complex,
        Conic,
        FinitePoint,
        Line,
        Point,
        PointVector,
        Real,
    )


def conic_from_poly(
    poly: Expr | Poly,
    *,
    x: Symbol = abc.x,
    y: Symbol = abc.y,
) -> Conic[Complex]:
    """Constructs a conic matrix from a two-variable quadratic polynomial.

    Returns a real conic for a polynomial with real coefficients.

    Input: `ax² + bxy + cy² + dx + ey + f`

    Output:
    ```
    ⎡a    b/2  d/2⎤
    ⎢b/2  c    e/2⎥
    ⎣d/2  e/2  f  ⎦
    ```
    """
    poly = Poly(poly, x, y)
    a = poly.coeff_monomial(x * x)
    b = poly.coeff_monomial(x * y) / 2
    c = poly.coeff_monomial(y * y)
    d = poly.coeff_monomial(x) / 2
    e = poly.coeff_monomial(y) / 2
    f = poly.coeff_monomial(1)
    return Matrix([[a, b, d], [b, c, e], [d, e, f]])


def conic_through_points[F: Real | Complex](
    p1: Point[F],
    p2: Point[F],
    p3: Point[F],
    p4: Point[F],
    p5: Point[F],
) -> Conic[F]:
    """Computes the conic that goes through the given points.

    Returns the conic matrix, or a zero matrix if the result is ambiguous. The result is
    unique if no 2 points coincide and no 4 points are collinear. The result is
    non-degenerate if no 3 points are collinear.

    *Algorithm*: Jürgen Richter-Gebert, Perspectives on Projective Geometry, section
    10.1
    """
    p1, p2, p3, p4, p5 = [point_to_vec3(p) for p in [p1, p2, p3, p4, p5]]
    # Two pairs of opposite sides of the quadrilateral p₁p₂p₃p₄.
    g1 = p1.cross(p2)
    g2 = p3.cross(p4)
    h1 = p1.cross(p4)
    h2 = p2.cross(p3)
    # Two line pair conics built from the opposite sides of the quadrilateral.
    # Both of them, as well as their linear combinations contain all of p₁…p₄.
    g = g1 * g2.T + g2 * g1.T
    h = h1 * h2.T + h2 * h1.T
    # The coefficients make p₅ᵀ·(λ·g + μ·h)·p₅ vanish.
    return g * p5.dot(h1) * p5.dot(h2) - h * p5.dot(g1) * p5.dot(g2)


def conics_from_points_and_tangent(
    p1: Point,
    p2: Point,
    p3: Point,
    p4: Point,
    tangent: Line,
) -> tuple[Conic[Complex], Conic[Complex]]:
    """Computes the two conics that go through four points and touch a line.

    For the ideal line as the tangent, the simpler
    [parabolas_through_points](#parabola.parabolas_through_points) may be used.

    Result for real, distinct points and a real tangent `t`. The diagonal points are
    where the line through two of the points meets the line through the other two. The
    sign is that of `(t·p₁)(t·p₂)(t·p₃)(t·p₄)·[p₁ p₂ p₃][p₁ p₂ p₄][p₁ p₃ p₄][p₂ p₃ p₄]`,
    where `[pᵢ pⱼ pₖ]` is the determinant of three points.

    | sign | position of points                  | result                       |
    |------|-------------------------------------|------------------------------|
    | +    | no diagonal point on `t`            | real non-degenerate conics   |
    | +    | one diagonal point on `t`           | non-degenerate + line pair ¹ |
    | +    | two diagonal points on `t`          | line pairs ¹                 |
    | -    | any                                 | complex conjugate conics ²   |
    | 0    | three collinear, no point on `t`    | 2x same line pair ³          |
    | 0    | three collinear, one of them on `t` | 2x same line pair ³ ⁵        |
    | 0    | three collinear, the fourth on `t`  | 2x same line pair ⁴          |
    | 0    | one on `t`, no three collinear      | 2x same non-degenerate conic |
    | 0    | two on `t`, any collinearity        | 2x same line pair ⁴ ⁵        |
    | 0    | three on `t`                        | zero matrices                |
    | 0    | four collinear                      | zero matrices                |

    ¹ Two lines, each through two of the points, meeting on `t`.<br>
    ² Non-degenerate.<br>
    ³ The line through the collinear points and one through the fourth point, meeting on
    `t`.<br>
    ⁴ The line through the points off `t`, and `t`.<br>
    ⁵ Depending on the order of the points, one of the conics may be a zero matrix.

    Two coincident points or a zero tangent result in zero matrices.

    *Formula*:
    [research/construction/conics_from_points_and_tangent.py](../src/research/construction/conics_from_points_and_tangent.py)
    """
    p1, p2, p3, p4 = [point_to_vec3(p) for p in [p1, p2, p3, p4]]
    # Same pencil of conics as in conic_through_points.
    g1 = p1.cross(p2)
    g2 = p3.cross(p4)
    h1 = p1.cross(p4)
    h2 = p2.cross(p3)
    g = g1 * g2.T + g2 * g1.T
    h = h1 * h2.T + h2 * h1.T
    # λ·g + μ·h touches the tangent t iff λ:μ = (√m ± √n)² : u², where
    # m = [t g₁ h₁]·[t g₂ h₂], n = [t g₁ h₂]·[t g₂ h₁], u = [t g₁ g₂]. The second
    # solution equals v² : (√m + √n)² with v = [t h₁ h₂], which stays non-zero
    # when t goes through g₁×g₂, i.e. when u = 0.
    sqrt_m = sqrt(tangent.dot(g1.cross(h1)) * tangent.dot(g2.cross(h2)))
    sqrt_n = sqrt(tangent.dot(g1.cross(h2)) * tangent.dot(g2.cross(h1)))
    u = tangent.dot(g1.cross(g2))
    v = tangent.dot(h1.cross(h2))
    return (
        g * (sqrt_m + sqrt_n) ** 2 + h * u**2,
        g * v**2 + h * (sqrt_m + sqrt_n) ** 2,
    )


def conic_from_focus_and_directrix[F: Real | Complex](
    focus: FinitePoint,
    directrix: Line,
    eccentricity: F,
) -> Conic[F]:
    """Constructs a conic from its focus, directrix and eccentricity.

    The result is never a circle, because the parameters can't determine its radius: all
    concentric circles share the same focus (their center), directrix (the ideal line)
    and eccentricity (0).

    Negating `eccentricity` gives the same conic, so the table lists only non-negative
    real, imaginary and infinite eccentricities. Other complex eccentricities yield
    complex conic matrices.

    Result by directrix, focus and eccentricity:

    | directrix | focus       | ecc.      | result                           |
    |-----------|-------------|-----------|----------------------------------|
    | ideal     | any         | 0         | zero matrix                      |
    | ideal     | any         | (0..∞)    | double ideal line                |
    | ideal     | any         | imaginary | double ideal line                |
    | finite    | ∈ directrix | [0..1)    | point conic at the focus         |
    | finite    | ∈ directrix | imaginary | point conic at the focus         |
    | finite    | ∈ directrix | 1         | double line ⟂ directrix at focus |
    | finite    | ∈ directrix | (1..∞)    | crossing lines through focus ¹   |
    | finite    | ∉ directrix | 0         | point conic at the focus         |
    | finite    | ∉ directrix | (0..1)    | ellipse (not a circle)           |
    | finite    | ∉ directrix | imaginary | imaginary ellipse (not a circle) |
    | finite    | ∉ directrix | 1         | parabola                         |
    | finite    | ∉ directrix | (1..∞)    | hyperbola ²                      |
    | any       | any         | ∞         | invalid (`zoo` / `nan` elements) |

    ¹ Symmetric to the directrix, at angle `atan(√(eccentricity²-1))` from its normal;
      perpendicular to each other if `eccentricity = √2`.<br>
    ² Rectangular if `eccentricity = √2`.

    The focus must be a finite point. An ideal focus yields a matrix with `zoo` or `nan`
    elements.

    *Formula*:
    [research/construction/conic_from_focus_and_directrix.py](../src/research/construction/conic_from_focus_and_directrix.py)
    """
    fx, fy = point_to_xy(focus)
    m1 = directrix * directrix.T
    m2 = Matrix([[-1, 0, fx], [0, -1, fy], [fx, fy, -(fx**2) - fy**2]])
    return m1 * eccentricity**2 + m2 * (directrix[0] ** 2 + directrix[1] ** 2)


def eccentricity(conic: Conic) -> Expr:
    """Computes the eccentricity of a conic section.

    The eccentricity is the constant ratio of a conic point's distance from a focus and
    from the corresponding directrix. See
    [conic_from_focus_and_directrix](#conic.conic_from_focus_and_directrix).

    Return value by conic type:

    | conic                           | eccentricity              |
    |---------------------------------|---------------------------|
    | circle, imaginary circle        | 0                         |
    | other real ellipse              | (0..1)                    |
    | other imaginary ellipse         | negative imaginary ¹      |
    | parabola                        | 1                         |
    | hyperbola                       | (1..∞), √2 if rectangular |
    | finite point conic              | [0..1) ²                  |
    | ideal point conic               | 1 ³                       |
    | parallel line pair, double line | 1 ³                       |
    | crossing line pair              | (1..∞), two values ⁴      |
    | conic containing the ideal line | `nan`                     |
    | zero matrix                     | `nan`                     |

    ¹ The conic equation only contains eccentricity², so the sign of an imaginary
      eccentricity is a convention. The negative sign makes the identities below hold
      for imaginary ellipses too.<br>
    ² A point conic created by
      [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(ellipse) has the same
      eccentricity as the ellipse. It's 0 for zero-radius circles.<br>
    ³ Like parabolas, these conics have a zero discriminant. As `ε → 0`, the parabolas
      `y² = εx + k` approach parallel lines if `k > 0`, a double line if `k = 0`, and an
      ideal point conic if `k < 0`. See
      [ConicNormFactor](#conic_direction.ConicNormFactor).<br>
    ⁴ One for each angle bisector, i.e. (generalized) focal axis. Evaluate
      `(eccentricity(conic), eccentricity(-conic))` to get both. Both are `√2` for
      perpendicular lines.

    *Identities*:
    - eccentricity = [linear_eccentricity](#central_conic.linear_eccentricity) /
      [primary_radius](#central_conic.primary_radius) — for non-degenerate central
      conics
    - eccentricity = [latus_rectum](#conic.latus_rectum) / (2 ·
      [focal_parameter](#conic.focal_parameter)) — for non-circular, non-degenerate
      conics
    - eccentricity = 1 /
      cos([asymptote_focal_axis_angle](#hyperbola.asymptote_focal_axis_angle)) — for
      hyperbolas
    - eccentricity = [primary_radius](#central_conic.primary_radius) /
      [center_directrix_distance](#central_conic.center_directrix_distance) — for
      non-degenerate central conics
    - eccentricity² = 1 - [focal_eigenvalue](#conic_direction.focal_eigenvalue) /
      [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)

    *Formula*:
    <https://en.wikipedia.org/wiki/Conic_section#Eccentricity_in_terms_of_coefficients><br>
    *Own research*:
    [research/conic_properties/focus_directrix_eccentricity.py](../src/research/conic_properties/focus_directrix_eccentricity.py)
    """
    a, b, c, *_ = conic_coefficients(conic)
    s = sqrt(((a - c) ** 2 + 4 * b**2).factor())
    norm_sign = ConicNormFactor(conic)
    # The denominator is negative for imaginary ellipses only.
    return sqrt(s) / sqrt(-norm_sign * conjugate_eigenvalue(conic))


def focal_parameter(conic: Conic) -> Expr:
    """Computes the signed distance from a conic's focus to the corresponding directrix.

    For symbolic parabolas,
    [parabola_focal_parameter](#parabola.parabola_focal_parameter) yields a simpler,
    branch-free expression.

    Return value by conic type:

    | conic                              | focal parameter |
    |------------------------------------|-----------------|
    | ellipse, parabola                  | positive real   |
    | hyperbola                          | negative real   |
    | circle, imaginary circle           | `zoo` ¹         |
    | other imaginary ellipse            | negative real ² |
    | zero-radius circle                 | `nan`           |
    | conic containing the ideal line    | `nan`           |
    | other degenerate conic             | 0               |

    ¹ The directrix is the ideal line.<br>
    ² The focus and the directrix are real, but lie on opposite sides of the center.

    *Sign*: `CD - CF`, where `C` is the center, `F` the focus and `D` the directrix. The
    distances are signed, positive towards the focus. Positive for parabolas.

    *Identities*:
    - focal_parameter = [latus_rectum](#conic.latus_rectum) / (2 ·
      [eccentricity](#conic.eccentricity)) — for non-circular conics
    - focal_parameter = [secondary_radius](#central_conic.secondary_radius)² /
      [linear_eccentricity](#central_conic.linear_eccentricity) — for non-degenerate
      central conics
    - focal_parameter = 2 · [focal_length](#conic.focal_length) — for parabolas
    - focal_parameter =
      [center_directrix_distance](#central_conic.center_directrix_distance) -
      [linear_eccentricity](#central_conic.linear_eccentricity) — for non-degenerate
      central conics

    *Formula*:
    [research/conic_properties/focal_parameter.py](../src/research/conic_properties/focal_parameter.py)
    """
    a, b, c, *_ = conic_coefficients(conic)
    det = conic.det()
    norm_sign = ConicNormFactor(conic)
    s = sqrt((a - c) ** 2 + 4 * b**2)
    # The denominator is negative for imaginary ellipses only.
    return (
        hyperbola_sign(conic)
        * sqrt(Abs(det) / s)
        / (-norm_sign * conjugate_eigenvalue(conic))
    )


def focal_length(conic: Conic) -> Expr:
    """Computes the signed distance from a conic's focus to the nearest vertex. Also
    known as the periapsis distance.

    For symbolic parabolas, [parabola_focal_length](#parabola.parabola_focal_length)
    yields a simpler, branch-free expression.

    Return value by conic type:

    | conic                               | focal length                    |
    |-------------------------------------|---------------------------------|
    | circle                              | radius                          |
    | other ellipse, parabola             | positive real                   |
    | hyperbola                           | negative real                   |
    | imaginary circle                    | imaginary radius ¹, `Im > 0` ²  |
    | other imaginary ellipse             | complex, `Re < 0`, `Im > 0` ²   |
    | conic containing the ideal line     | `nan`                           |
    | other degenerate conic              | 0                               |

    ¹ Equals the [primary radius](#central_conic.primary_radius).<br>
    ² The offset of one of the two complex conjugate vertices from the focus, along the
      focal axis.

    *Sign*: `CV - CF`, where `C` is the center, `F` the focus and `V` the nearest
    vertex. The distances are signed, positive towards the focus. Positive for
    parabolas.

    *Identities*:
    - focal_length = [focal_parameter](#conic.focal_parameter) ·
      [eccentricity](#conic.eccentricity) / ([eccentricity](#conic.eccentricity) + 1) —
      for non-circular conics
    - focal_length = [primary_radius](#central_conic.primary_radius) -
      [linear_eccentricity](#central_conic.linear_eccentricity) — for non-degenerate
      central conics
    - focal_length = [focal_parameter](#conic.focal_parameter) / 2 — for parabolas

    *Formula*:
    [research/conic_properties/focal_length.py](../src/research/conic_properties/focal_length.py)
    """
    a, b, c, *_ = conic_coefficients(conic)
    det = conic.det()
    norm_sign = ConicNormFactor(conic)
    s = sqrt((a - c) ** 2 + 4 * b**2)
    q = -norm_sign * conjugate_eigenvalue(conic)
    # q is negative for imaginary ellipses only.
    return hyperbola_sign(conic) * sqrt(Abs(det)) / (q ** Rational(3, 2) + q * sqrt(s))


def latus_rectum(conic: Conic) -> Expr:
    """Computes the length of the chord through a focus, parallel to the directrix.

    For symbolic parabolas, [parabola_latus_rectum](#parabola.parabola_latus_rectum)
    yields a simpler, branch-free expression.

    Return value by conic type:

    | conic                         | latus rectum                   |
    |-------------------------------|--------------------------------|
    | other ellipse                 | positive real                  |
    | hyperbola                     | negative real ¹                |
    | other imaginary ellipse       | positive imaginary             |
    | parabola                      | = 2·focal parameter            |
    | circle, imaginary circle      | = diameter                     |
    | point conic, finite line pair | 0                              |
    | any line ∪ ideal line         | `nan`                          |
    | zero matrix                   | `nan`                          |

    ¹ Negative like the hyperbola's [focal parameter](#conic.focal_parameter), so that
      the identities below hold for all non-circular conics.

    *Identities*:
    - latus_rectum = 2 · [focal_parameter](#conic.focal_parameter) ·
      [eccentricity](#conic.eccentricity) — for non-circular conics
    - latus_rectum = 2 · [secondary_radius](#central_conic.secondary_radius)² /
      [primary_radius](#central_conic.primary_radius) — for non-degenerate central
      conics

    *Formula*:
    [research/conic_properties/latus_rectum.py](../src/research/conic_properties/latus_rectum.py)
    """
    return hyperbola_sign(conic) * sqrt(
        -4 * conic.det() / conjugate_eigenvalue(conic) ** 3
    )


def focal_axis(conic: Conic) -> Line:
    """Returns the axis of symmetry going through conic's focus point(s).

    Properties:
    - Returns `[0, 0, 0]ᵀ` for circles and
      [circular conics](#conic_classes.is_circular).
    - Point conics constructed by
      [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(ellipse) preserve the
      focal axis of the original real or imaginary ellipse.
    - Line pair conics constructed by
      [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(hyperbola) have no
      such property.
    - For crossing lines `l₁` and `l₂`, the focal axis of
      [line_pair_conic](#degenerate_conic.line_pair_conic)(l₁, l₂) and
      [angle_bisector](#line.angle_bisector)(l₁, l₂) coincide.
    - The focal axis of parallel line pairs is their center line; that of double lines
      is the line itself.
    """
    x, y = direction_to_xy(focal_axis_direction(conic))
    return polar_line(conic, (-y, x, 0))


def conjugate_axis(conic: Conic) -> Line:
    """Returns the axis of symmetry through the conic's
    [generalized center point](#conic.projective_conic_center), perpendicular to the
    focal axis.

    It's the [polar line](#conic.polar_line) of the ideal point representing the
    [focal axis direction](#conic_direction.focal_axis_direction).

    Result by conic type:

    | conic                              | result                           |
    |------------------------------------|----------------------------------|
    | real/imaginary ellipse, not circle | through the center, ⊥ focal axis |
    | hyperbola                          | through the center, ⊥ focal axis |
    | parabola                           | ideal line                       |
    | real/imaginary/zero-radius circle  | `[0, 0, 0]ᵀ`                     |
    | other finite point conic ¹         | through the point, ⊥ focal axis  |
    | crossing lines                     | angle bisector ²                 |
    | other degenerate conic             | `[0, 0, 0]ᵀ`                     |

    ¹ Point conics constructed by
    [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(ellipse) preserve the
    conjugate axis of the original real or imaginary ellipse.<br>
    ² [angle_bisector](#line.angle_bisector)(l₁, -l₂) for
    [line_pair_conic](#degenerate_conic.line_pair_conic)(l₁, l₂). The
    [focal axis](#conic.focal_axis) is the other angle bisector.
    """
    return polar_line(conic, focal_axis_direction(conic))


def directrix_pair_conic(conic: Conic) -> Conic:
    """Computes the line pair conic formed by the directrices of a conic.

    For non-degenerate conics, each directrix is the [polar](#conic.polar_line) of its
    focus. By
    [Plücker's definition](https://en.wikipedia.org/wiki/Focus_(geometry)#Generalizations),
    the foci are where the tangents through the
    [circular points](#point.CIRCULAR_POINTS) meet, so a circle's center is a double
    focus. A parabola's second focus is its ideal point, as a limiting case. Both points
    have the ideal line as their polar.

    Result by conic type:

    | conic                                        | result                 |
    |----------------------------------------------|------------------------|
    | real/imaginary ellipse, not circle           | two real directrices   |
    | hyperbola                                    | two real directrices   |
    | parabola                                     | directrix ∪ ideal line |
    | non-circular finite point conic              | 2x conjugate axis      |
    | crossing lines                               | 2x conjugate axis      |
    | circle, imaginary circle                     | 2x ideal line          |
    | parallel lines                               | 2x ideal line          |
    | ideal point conic                            | 2x ideal line          |
    | finite ∪ ideal line                          | 2x ideal line          |
    | zero-radius circle, double line, zero matrix | zero matrix            |

    *Research*:
    [research/conic_properties/directrix_pair_conic.py](../src/research/conic_properties/directrix_pair_conic.py)
    """
    return conic * diag(1, 1, 0) * conic - conjugate_eigenvalue(conic) * conic


def directrices(conic: Conic) -> tuple[Line | MatrixExpr, Line | MatrixExpr]:
    """Computes the directrices of a conic.

    For central conics, the `n`th directrix belongs to the `n`th focus returned by
    [central_conic_foci](#central_conic.central_conic_foci), so the first directrix
    belongs to the focus in the
    [focal axis direction](#conic_direction.focal_axis_direction) from the center. For
    non-degenerate conics, each directrix is its focus's [polar line](#conic.polar_line)
    up to scale.

    A parabola's directrices are its [directrix](#parabola.parabola_directrix) and the
    ideal line, the polar of its ideal point. Use
    [parabola_directrix](#parabola.parabola_directrix) for the finite directrix alone.

    Result by conic type:

    | conic                                    | result                              |
    |------------------------------------------|-------------------------------------|
    | hyperbola, ellipse (not circle)          | two real directrices in focus order |
    | imaginary ellipse (not circle)           | two real directrices in focus order |
    | parabola                                 | directrix, ideal line in any order  |
    | circle, imaginary circle                 | 2x ideal line                       |
    | zero-radius circle                       | 2x `[0, 0, 0]ᵀ`                     |
    | other finite point conic, crossing lines | 2x conjugate axis                   |
    | parallel lines, ideal point conic        | 2x ideal line                       |
    | finite ∪ ideal line                      | 2x ideal line                       |
    | double line, zero matrix                 | 2x `[0, 0, 0]ᵀ`                     |

    For symbolic conics the lines may be unevaluated `MatrixExpr`s, like for
    [split_to_lines](#degenerate_conic.split_to_lines). For central conics,
    [central_conic_directrices](#central_conic.central_conic_directrices) always returns
    explicit matrices.

    *Sign*: each directrix's [normal vector](#line.line_normal) points in the direction
    from its focus to the center. Hence an ellipse lies on the
    [positive side](#distance.point_line_distance) of both directrices, each hyperbola
    branch on the negative side of its own directrix, and a parabola on the positive
    side of its directrix, like for [parabola_directrix](#parabola.parabola_directrix).
    The orientation of ideal lines and coinciding directrices is unspecified.

    *Identities* for all central conics:
    - [point_line_distance](#distance.point_line_distance)(center, directrixᵢ) =
      [center_directrix_distance](#central_conic.center_directrix_distance)(conic)
    - [point_line_distance](#distance.point_line_distance)(focusᵢ, directrixᵢ) =
      [focal_parameter](#conic.focal_parameter)(conic)

    *Algorithm*: splits [directrix_pair_conic](#conic.directrix_pair_conic) like
    [split_to_lines](#degenerate_conic.split_to_lines), but chooses the sign of the
    lines' intersection point to put them in the order above, then orients them. Like
    there, the only branches are the pivot selections.

    *Formula*:
    [research/conic_properties/directrix_pair_conic.py](../src/research/conic_properties/directrix_pair_conic.py)
    """
    # For central conics, [x, y] points from the center to the first focus.
    x, y, _ = focal_axis_direction(conic)

    directrix_pair = directrix_pair_conic(conic)
    # The directrices' intersection up to sign, see split_to_lines.
    q = outer_product_root(-directrix_pair.adjugate())
    # The sign of q sets the order of the lines. Make q a positive multiple of
    # [-y, x, 0].
    q *= sign(x * q[1] - y * q[0])
    # Flip it for hyperbolas, whose directrix pair conic has a negative scale.
    q *= hyperbola_sign(conic)
    # SymPy's stubs type q (the result of Matrix *= Expr) as Expr (fix upstream).
    line1, line2 = pivot_column_and_row(directrix_pair - skew_matrix(q))  # pyright: ignore[reportCallIssue, reportArgumentType]

    def sign_or_one(real_value: Expr) -> Expr:
        return sign(real_value) + KroneckerDelta(real_value, 0)

    # Flip the lines whose normals point against the focus-to-center directions,
    # -[x, y] for line1 and [x, y] for line2. Ideal lines have zero normals; keep
    # them as they are.
    # SymPy's stubs type MatrixExpr * Expr as Expr (fix upstream).
    return (  # pyright: ignore[reportReturnType]
        line1 * sign_or_one(-(line1[0] * x + line1[1] * y)),
        line2 * sign_or_one(line2[0] * x + line2[1] * y),
    )


def ideal_points(
    conic: Conic[Complex],
) -> tuple[PointVector[Complex] | MatrixExpr, PointVector[Complex] | MatrixExpr]:
    """Computes the ideal points on a conic section.

    Result by conic type:

    | conic                                        | result                    |
    |----------------------------------------------|---------------------------|
    | [circular conic](#conic_classes.is_circular) | `CIRCULAR_POINTS` ¹       |
    | real/imaginary ellipse, finite point conic   | complex conjugate pair    |
    | hyperbola                                    | asymptote directions      |
    | parabola                                     | 2x axis direction         |
    | crossing finite line pair                    | the lines' ideal points   |
    | parallel or coinciding finite lines          | 2x the lines' ideal point |
    | ideal point conic                            | 2x the point              |
    | conic containing the ideal line              | 2x `[0, 0, 0]ᵀ`           |

    ¹ Up to scale, see [CIRCULAR_POINTS](#point.CIRCULAR_POINTS).

    May return unevaluated `MatrixExpr`s for symbolic conics.

    The computation is based on intersecting the conic with the ideal line, i.e. solving
    the homogeneous quadratic equation `[x, y, 0]·C·[x, y, 0]ᵀ = 0`. The sign of
    `b² - a·c`, a quarter of its discriminant, tells whether the points are real or
    complex, and whether they coincide.

    An alternative formula for non-degenerate central conics is
    `[r₁·cos(α) ∓ 𝑖·r₂·sin(α), r₁·sin(α) ± 𝑖·r₂·cos(α), 0]ᵀ`, where `α` is the angle
    between the focal axis and the x-axis, and `r₁` and `r₂` are the conic radii. Note
    that `r₂` is imaginary in case of hyperbolas.

    *Research*:
    [research/conic_properties/ideal_points.py](../src/research/conic_properties/ideal_points.py)
    """
    a, b, c, *_ = conic_coefficients(conic)
    disc = sqrt(b * b - a * c)
    intersections = Matrix([[c, -b - disc, 0], [-b + disc, a, 0], [0, 0, 0]])
    return pivot_column_and_row(intersections)


def projective_conic_center[F: Real | Complex](conic: Conic[F]) -> PointVector[F]:
    """Computes the generalized projective center of a conic.

    It's equivalent to [conic_center](#central_conic.conic_center) (returns a finite
    point) for
    - real and imaginary ellipses
    - hyperbolas
    - conics consisting of a single finite (Euclidean) point
    - crossing finite line pairs

    For parabolas returns the ideal point on it
    ([proof](../src/research/conic_properties/parabola_center.py))

    For other line pair conics and ideal point conics returns `[0, 0, 0]ᵀ`.
    """
    return conic.col(0).cross(conic.col(1))


def pole_point[F: Real | Complex](
    conic: Conic[F], polar_line: Line[F]
) -> PointVector[F]:
    """Computes the pole point of a conic with respect to the given polar line.

    If the conic is degenerate, i.e. it factors into `l₁` and `l₂` real or complex
    conjugate lines, the pole is
    - `[0, 0, 0]ᵀ` if `l₁`, `l₂`, and `polar_line` are concurrent;
    - the intersection of `l₁` and `l₂` otherwise.

    See [polar_line](#conic.polar_line) for references and example pole/polar
    relationships.
    """
    return conic.adjugate() * polar_line


@overload
def polar_line[F: Real | Complex](conic: Conic[F], pole_point: Point[F]) -> Line[F]: ...
@overload
def polar_line[F: Real | Complex](
    conic: Conic[F], pole_point: MatrixExpr
) -> Line[F] | MatrixExpr: ...
def polar_line[F: Real | Complex](
    conic: Conic[F],
    pole_point: Point[F] | MatrixExpr,
) -> Line[F] | MatrixExpr:
    """Computes the polar line of a conic for a given pole point.

    Example pole/polar relationships:

    | Pole                     | Polar                     |
    |--------------------------|---------------------------|
    | any point                | `conic * pole_point`      |
    | any point on conic       | tangent through the point |
    | hyperbola ideal point    | asymptote                 |
    | center                   | ideal line                |
    | any ideal point          | line through conic center |
    | focus                    | directrix                 |
    | any point on directrix   | line through focus        |
    | ideal point on directrix | focal axis                |

    References:
    - https://en.wikipedia.org/wiki/Pole_and_polar#Calculating_the_pole_of_a_line
    - Berndt Schwerdtfeger,
      [Invariants of curves of second order](https://berndt-schwerdtfeger.de/wp-content/uploads/pdf/c2.pdf),
      §3.5. Tangents and polars.

    """
    return conic * point_to_vec3(pole_point)


def tangent_pair_conic[F: Real | Complex](conic: Conic[F], point: Point[F]) -> Conic[F]:
    """Computes the line pair conic consisting of the two tangent lines of a conic
    through a point.

    The result is real for real inputs, even if the tangents are complex.

    Unlike [tangents_through_point](#conic.tangents_through_point), it doesn't split the
    line pair, so the result is always an explicit matrix.

    Result by conic type and point position, for real inputs:

    | conic                    | point        | result                         |
    |--------------------------|--------------|--------------------------------|
    | non-degenerate           | on the conic | double line: the tangent       |
    | non-degenerate           | outside ¹    | line pair: the tangents        |
    | non-degenerate           | inside ¹     | complex conjugate lines        |
    | line pair, point conic   | singular ²   | zero matrix                    |
    | line pair, point conic   | other        | double line via singular point |
    | double line, zero matrix | any          | zero matrix                    |

    ¹ See [is_outside](#incidence.is_outside) and [is_inside](#incidence.is_inside).
      Every real point is inside an imaginary ellipse.<br>
    ² Points `p` with `C·p = 0`. See [extract_point](#degenerate_conic.extract_point).

    *Formula*: `skew(p)ᵀ·adj(C)·skew(p)`

    *Proof*:
    1. A line `l` is tangent to `C` iff `lᵀ·adj(C)·l = 0`.
    2. A point `q` is on a tangent through `p` iff the line through them,
       `p⨯q = skew(p)·q`, is tangent.
    3. Substituting 2 into 1: `qᵀ·skew(p)ᵀ·adj(C)·skew(p)·q = 0`.
    """
    skew = skew_matrix(point_to_vec3(point))
    return skew.T * conic.adjugate() * skew


def tangents_through_point(
    conic: Conic[Complex],
    point: Point[Complex],
) -> tuple[Line[Complex] | MatrixExpr, Line[Complex] | MatrixExpr]:
    """Computes the two tangent lines of a conic through a point.

    They touch the conic where the point's [polar line](#conic.polar_line) intersects
    it.

    Result by conic type and point position, for real inputs:

    | conic                    | point        | result                         |
    |--------------------------|--------------|--------------------------------|
    | non-degenerate           | on the conic | the tangent, twice             |
    | non-degenerate           | outside ¹    | the two tangents               |
    | non-degenerate           | inside ¹     | complex conjugate lines        |
    | line pair, point conic   | singular ²   | `[0, 0, 0]ᵀ`, twice            |
    | line pair, point conic   | other        | line via singular point, twice |
    | double line, zero matrix | any          | `[0, 0, 0]ᵀ`, twice            |

    ¹ See [is_outside](#incidence.is_outside) and [is_inside](#incidence.is_inside).
      Every real point is inside an imaginary ellipse.<br>
    ² Points `p` with `C·p = 0`. See [extract_point](#degenerate_conic.extract_point).

    The lines may be unevaluated `MatrixExpr`s for symbolic inputs.

    *Algorithm*: the dual of [conic_x_line](#intersection.conic_x_line).
    """
    point = point_to_vec3(point)
    skew = skew_matrix(point)
    # The tangent pair conic, inlined because alpha must match its exact scale.
    t = skew.T * conic.adjugate() * skew
    alpha = sqrt(-conic.det() * quadratic_form(conic, point))
    return pivot_column_and_row(t + alpha * skew)
