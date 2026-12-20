from typing import TYPE_CHECKING

from sympy import factor
from sympy.core.logic import fuzzy_and, fuzzy_not, fuzzy_or

from lib.matrix import conic_coefficients, is_definite_matrix, is_real_matrix

if TYPE_CHECKING:
    from lib.type_aliases import Complex, Conic, Simplifier


def is_degenerate(
    conic: Conic[Complex],
    *,
    simplifier: Simplifier = lambda expr: expr,
) -> bool | None:
    """Tells whether the conic is degenerate.

    Degenerate conics consist of a single projective point or a pair of
    projective lines. The zero matrix is also considered degenerate.

    Takes an optional `simplifier` callback that simplifies the conic matrix
    determinant before it gets compared to zero. Returns `None` if the result
    is undecidable.
    """
    return simplifier(conic.det()).is_zero


def is_nondegenerate(
    conic: Conic[Complex],
    *,
    simplifier: Simplifier = lambda expr: expr,
) -> bool | None:
    """Tells whether the conic is non-degenerate.

    Non-degenerate conics include real or imaginary ellipses, parabolas and
    hyperbolas.

    Takes an optional `simplifier` callback that simplifies the conic matrix
    determinant before it gets compared to zero. Returns `None` if the result
    is undecidable.
    """
    return fuzzy_not(simplifier(conic.det()).is_zero)


def is_central_conic(
    conic: Conic[Complex],
    *,
    simplifier: Simplifier = lambda expr: expr,
) -> bool | None:
    """Tells whether a conic has a finite center of symmetry.

    The center may have complex coordinates if the conic's coefficients are complex.

    Takes an optional `simplifier` callback that simplifies the central
    conicness polynomial before it gets compared to zero. Returns `None` if
    the result is undecidable.
    """
    return fuzzy_not(simplifier(conic[:2, :2].det()).is_zero)


def is_finite_conic(
    conic: Conic[Complex],
    *,
    simplifier: Simplifier = factor,
) -> bool | None:
    """Tells whether all points on the conic are finite.

    Returns `False` if any coefficient is non-real.

    Takes an optional `simplifier` callback that simplifies the finiteness
    polynomial before it gets compared to zero. Returns `None` if the result
    is undecidable.
    """
    return fuzzy_and(
        [is_real_matrix(conic), simplifier(conic[:2, :2].det()).is_positive],
    )


def is_imaginary_ellipse(
    conic: Conic[Complex],
    *,
    simplifier: Simplifier = lambda expr: expr,
) -> bool | None:
    """Tells whether the conic is an imaginary ellipse.

    Imaginary ellipses have real center and focus points, but imaginary radii
    and eccentricity. In addition, all solutions of their conic equations are
    points with complex coordinates.

    Returns `False` if any coefficient is non-real.

    Takes an optional `simplifier` callback that simplifies the polynomials
    whose signs decide the conic type. Returns `None` if the result is
    undecidable.
    """
    return fuzzy_and(
        [is_real_matrix(conic), is_definite_matrix(conic, simplifier=simplifier)],
    )


def is_ellipse(
    conic: Conic[Complex],
    *,
    simplifier: Simplifier = lambda expr: expr,
) -> bool | None:
    """Tells whether the conic is an ellipse.

    Returns `False` for
    [imaginary ellipses](#conic_classes.is_imaginary_ellipse) and for conics
    with non-real coefficients.

    Takes an optional `simplifier` callback that simplifies the polynomials
    whose signs decide the conic type. Returns `None` if the result is
    undecidable.
    """
    return fuzzy_and(
        [
            is_real_matrix(conic),
            is_nondegenerate(conic, simplifier=simplifier),
            simplifier(conic[:2, :2].det()).is_positive,
            fuzzy_not(is_definite_matrix(conic, simplifier=simplifier)),
        ],
    )


def is_circle(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic is a circle.

    Returns `False` if any coefficient is non-real, unlike
    [is_complex_circle](#conic_classes.is_complex_circle). Returns `None` if
    undecidable.
    """
    a, b, c, *_ = conic_coefficients(conic)
    return fuzzy_and(
        [
            is_real_matrix(conic),
            (a - c).expand().is_zero,
            b.is_zero,
            (a * conic.det()).is_negative,
        ],
    )


def is_complex_circle(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic is a circle with real or complex coefficients.

    Such conics are non-degenerate and go through the circular points
    `(1, ±i, 0)`. They include the imaginary circles. Returns `None` if
    undecidable.
    """
    return fuzzy_and([is_nondegenerate(conic), is_circular(conic)])


def is_parabola(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic is a parabola.

    Returns `False` if any coefficient is non-real, unlike
    [is_complex_parabola](#conic_classes.is_complex_parabola). Returns `None` if
    undecidable.
    """
    return fuzzy_and([is_real_matrix(conic), is_complex_parabola(conic)])


def is_complex_parabola(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic is a parabola with real or complex coefficients.

    Such conics are non-degenerate and touch the ideal line. Returns `None` if
    undecidable.
    """
    return fuzzy_and([is_nondegenerate(conic), conic[:2, :2].det().is_zero])


def is_hyperbola(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic is a hyperbola.

    Returns `False` if any coefficient is non-real. Returns `None` if undecidable.
    """
    return fuzzy_and(
        [
            is_real_matrix(conic),
            is_nondegenerate(conic),
            conic[:2, :2].det().is_negative,
        ],
    )


def is_rectangular_hyperbola(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic is a rectangular hyperbola.

    It's also called equilateral hyperbola or right hyperbola.

    *Definition and properties*:
    <https://mathworld.wolfram.com/RectangularHyperbola.html>

    Returns `False` if any coefficient is non-real. Returns `None` if undecidable.
    """
    a, c, _ = conic.diagonal().flat()
    return fuzzy_and([is_real_matrix(conic), is_nondegenerate(conic), (a + c).is_zero])


def is_circular(conic: Conic[Complex]) -> bool | None:
    """Tells whether there is a single center point around which the conic is
    invariant under all rotations.

    Circles, imaginary circles, zero-radius circles have such circular symmetry.
    Double ideal lines are not considered circular. The center may have complex
    coordinates if the conic's coefficients are complex.

    Returns `None` if undecidable.
    """
    a, b, c, *_ = conic_coefficients(conic)
    return fuzzy_and([fuzzy_not(a.is_zero), b.is_zero, (a - c).expand().is_zero])


def is_line_pair(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic is the union of two real projective lines.

    A conic is a line pair, such as `x² - y² = 0`, iff it
     - is degenerate,
     - is not the zero matrix, and
     - splits to two real lines.

    The lines may coincide, be parallel, or include the ideal line.

    Returns `False` if any coefficient is non-real. Returns `None` if undecidable.
    """
    a, b, c, d, e, f = conic_coefficients(conic)
    return fuzzy_and(
        [
            is_real_matrix(conic),
            is_degenerate(conic),
            fuzzy_not(conic.is_zero_matrix),
            # A degenerate conic has -adj(C) = q·qᵀ, where q is the lines'
            # intersection point (research/matrices/line_pair_adjugate.py).
            # The lines are real iff q is real, i.e. q₁² = e² - c·f,
            # q₂² = d² - a·f and q₃² = b² - a·c are all non-negative.
            (e * e - c * f).factor().is_nonnegative,
            (d * d - a * f).factor().is_nonnegative,
            (b * b - a * c).factor().is_nonnegative,
        ],
    )


def is_double_line(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic consists of two coincident real projective lines.

    Returns `False` if any coefficient is non-real, unlike
    [is_complex_double_line](#conic_classes.is_complex_double_line). Returns
    `None` if undecidable.
    """
    return fuzzy_and([is_real_matrix(conic), is_complex_double_line(conic)])


def is_complex_double_line(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic consists of two coincident real or complex
    projective lines.

    Returns `None` if undecidable.
    """
    # The conic represents a double line iff its matrix has rank 1.
    #
    # A matrix has rank ≤ 1 iff the cross product of every pair of columns is
    # zero, or equivalently its adjugate is the zero matrix.
    return fuzzy_and(
        [
            conic.adjugate().is_zero_matrix,
            fuzzy_not(conic.is_zero_matrix),
        ],
    )


def is_point_conic(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic consists of a single real projective point.

    A conic is a point conic, such as `x² + y² = 0` or `y² + 1 = 0`, iff it
     - is degenerate, and
     - splits to two non-real complex conjugate lines.

    The point is the lines' only real point, their intersection. It may be
    [finite](#conic_classes.is_finite_point_conic) or
    [ideal](#conic_classes.is_ideal_point_conic).

    Returns `False` if any coefficient is non-real. Returns `None` if undecidable.
    """
    a, b, c, d, e, f = conic_coefficients(conic)
    return fuzzy_and(
        [
            is_real_matrix(conic),
            is_degenerate(conic),
            # A degenerate conic has -adj(C) = q·qᵀ, where q is the lines'
            # intersection point (research/matrices/line_pair_adjugate.py).
            # The lines are complex iff q is imaginary, i.e. any of
            # q₃² = b² - a·c, q₂² = d² - a·f and q₁² = e² - c·f is negative.
            fuzzy_or(
                [
                    (b * b - a * c).factor().is_negative,
                    (d * d - a * f).factor().is_negative,
                    (e * e - c * f).factor().is_negative,
                ],
            ),
        ],
    )


def is_finite_point_conic(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic consists of a single finite (Euclidean) point.

    Returns `False` if any coefficient is non-real. Returns `None` if undecidable.
    """
    return fuzzy_and([is_degenerate(conic), is_finite_conic(conic)])


def is_ideal_point_conic(conic: Conic[Complex]) -> bool | None:
    """Tells whether the conic consists of a single ideal point.

    A conic is an ideal point conic, such as `y² + 1 = 0`, iff it
     - is degenerate,
     - has coinciding ideal points, and
     - splits to two non-real complex conjugate lines.

    Returns `False` if any coefficient is non-real. Returns `None` if undecidable.
    """
    a, b, c, d, e, f = conic_coefficients(conic)
    return fuzzy_and(
        [
            is_real_matrix(conic),
            # The conic has a single ideal point iff a·x² + 2b·xy + c·y² = 0,
            # its intersection with the ideal line, has a double root.
            (a * c - b * b).expand().is_zero,
            # det(C) = (a·c - b²)·f - (a·e² - 2b·d·e + c·d²), so given the
            # above, the conic is degenerate iff the second term is zero.
            (a * e * e - 2 * b * d * e + c * d * d).is_zero,
            # A degenerate conic has -adj(C) = q·qᵀ, where q is the lines'
            # intersection point (research/matrices/line_pair_adjugate.py).
            # The lines are complex iff q is imaginary. q₃² = b² - a·c = 0,
            # so it's enough to check q₁² = e² - c·f and q₂² = d² - a·f.
            fuzzy_or(
                [
                    (d * d - a * f).factor().is_negative,
                    (e * e - c * f).factor().is_negative,
                ],
            ),
        ],
    )
