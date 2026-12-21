from typing import TYPE_CHECKING, cast

from sympy import (
    Expr,
    I,
    Integer,
    MatrixBase,
    MatrixExpr,
    Piecewise,
    S,
    sign,
    sqrt,
)
from sympy.core.function import DefinedFunction
from sympy.core.logic import fuzzy_and, fuzzy_or
from sympy.core.parameters import global_parameters

from lib.math import sqrt_complex
from lib.matrix import conic_coefficients
from lib.point import ideal_point

if TYPE_CHECKING:
    from lib.type_aliases import Conic, PointVector, Simplifier


class ConicNormFactor(DefinedFunction):
    """Computes a normalization factor (±1) for a conic matrix `C`.

    *Geometric meaning*: The equation of the normalized conic `N = ConicNormFactor(C)·C`
    is positive at the points [inside](#incidence.is_inside) the conic and negative at
    the points [outside](#incidence.is_outside). For real non-degenerate conics, the
    inside points are the ones on the focus side(s), through which no real tangent
    passes.

    *Linear algebra meaning*: The first applicable rule determines the factor.

    1. If `det(C) ≠ 0`, the factor `sign(det(C))` makes `det(N)` positive.
    2. If the upper left 2×2 block `[[a, b], [b, c]]` is semidefinite and nonzero
       (`b² ≤ a·c` and `a+c ≠ 0`), the factor `-sign(a+c)` makes it negative
       semidefinite in `N`. If `C` is semidefinite, `N` becomes negative semidefinite
       too.
    3. If `C` is semidefinite and nonzero, the factor `-sign(f)` where `f = C[2, 2]`
       makes `N` negative semidefinite. After rule 2, this only applies when `f` is the
       only nonzero element of `C`.
    4. Otherwise, the factor is 1.

    The table lists the definiteness of `N` and of its upper left 2×2 block. Circles
    count as ellipses.

    | conic               | N             | N[:2, :2]       | factor                   |
    |---------------------|---------------|-----------------|--------------------------|
    | ellipse             | indefinite    | neg. definite   | `sign(det) = -sign(a+c)` |
    | imaginary ellipse   | pos. definite | pos. definite   | `sign(det) = sign(a+c)`  |
    | parabola            | indefinite    | neg. semidef. ¹ | `sign(det) = -sign(a+c)` |
    | hyperbola           | indefinite    | indefinite      | `sign(det)`              |
    | finite point conic  | neg. semidef. | neg. definite   | `-sign(a+c)`             |
    | ideal point conic   | neg. semidef. | neg. semidef.   | `-sign(a+c)`             |
    | parallel lines      | indefinite    | neg. semidef.   | `-sign(a+c)`             |
    | finite double line  | neg. semidef. | neg. semidef.   | `-sign(a+c)`             |
    | double ideal line   | neg. semidef. | zero            | `-sign(f)`               |
    | crossing lines      | indefinite    | indefinite      | 1                        |
    | finite ∪ ideal line | indefinite    | zero            | 1                        |
    | zero matrix         | zero          | zero            | 1                        |

    ¹ Follows from the normalized conic equation being positive at the focus
      ([proof](../src/research/conic_properties/normalized_parabola.py)).

    Consequences of the rules above:

    1. Makes the inside points of non-degenerate conics evaluate to positive.<br>
       `det(C)·ConicNormFactor(C) = |det(C)|` holds for all conic types.
    2. Keeps the normalization continuous: as `ε → 0`, the normalized parabolas
       `y² = εx + k` converge to the normalized parallel lines (`k > 0`), double line
       (`k = 0`) or ideal point conic (`k < 0`).
    3. Normalizes the double ideal line the same way as the finite double lines
       (negative semidefinite).
    4. Crossing lines, finite ∪ ideal line and the zero matrix have no preferred
       normalization: `ConicNormFactor(C) = ConicNormFactor(-C) = 1`.

    `ConicNormFactor` takes an optional `simplifier` callback that simplifies the
    polynomials before their signs get determined. Symbolic conics may remain
    unevaluated if undecidable. Since the unevaluated function doesn't remember the
    simplifier, use `expr.doit(simplifier=...)` to retry the evaluation later.
    """

    # Implies is_real = True, is_integer = True, and is_nonzero = True.
    is_odd = True

    # mypy expects the return type to be ConicNormFactor
    def __new__(  # type: ignore[misc]
        cls,
        conic: Conic,
        *,
        simplifier: Simplifier = lambda expr: expr,
        evaluate: bool | None = None,
    ) -> Expr:
        """Creates the factor, simplifying the polynomials with `simplifier`."""
        # SymPy's `eval` hook would only receive the Basic args, not
        # `simplifier`, so the evaluation happens here.
        if evaluate is None:
            evaluate = global_parameters.evaluate
        # SymPy may rebuild the function with a substituted non-matrix argument,
        # e.g. a Dummy in solve() or decompogen().
        if not evaluate or not isinstance(conic, MatrixBase | MatrixExpr):
            return super().__new__(cls, conic, evaluate=False)

        det = simplifier(conic.det())
        if det.is_nonzero:  # implies det.is_real
            return sign(det)  # ±1 if det's sign is known

        if det.is_zero:
            factor = _degenerate_conic_norm_factor(conic, simplifier)
            if factor is not None:
                return factor

        # It's undecidable whether the conic is degenerate. The result is
        # valid if sign(det) and the degenerate conic's factor agree.
        if det.is_nonnegative and _degenerate_conic_norm_factor(conic, simplifier) == 1:
            return S.One

        if (
            det.is_nonpositive
            and _degenerate_conic_norm_factor(conic, simplifier) == -1
        ):
            return S.NegativeOne

        return super().__new__(cls, conic, evaluate=False)

    def doit(self, **hints: object) -> Expr:
        """Retries the evaluation, simplifying with the `simplifier` hint."""
        conic = cast("Conic", self.args[0])
        if hints.get("deep", True):
            conic = conic.doit(**hints)
        simplifier = cast("Simplifier", hints.get("simplifier", lambda expr: expr))
        return ConicNormFactor(conic, simplifier=simplifier)

    def _eval_Abs(self) -> Integer:  # noqa: N802 (hook name looked up by Abs)
        return S.One

    def _eval_power(self, exponent: Expr) -> Expr | None:
        if exponent.is_even:
            return S.One
        if exponent.is_odd:
            return self
        return None


def _degenerate_conic_norm_factor(
    conic: Conic,
    simplifier: Simplifier,
) -> Expr | None:
    """Computes `ConicNormFactor` for degenerate conics.

    The factor is -1 in two cases, and 1 otherwise:
    - The discriminant `b² - a·c` is ≤ 0 and the trace `a+c` is positive. This covers
      point conics, parallel lines and finite double lines. A nonzero semidefinite 2×2
      block has the sign of its trace, so the factor makes the block negative
      semidefinite.
    - The conic is a double ideal line with `f > 0`.
    """
    a, b, c, d, e, f = conic_coefficients(conic)
    trace = a + c
    disc = simplifier(b * b - a * c)
    flip = fuzzy_or(
        [
            fuzzy_and([trace.is_positive, disc.is_nonpositive]),
            fuzzy_and([f.is_positive, *(x.is_zero for x in (a, b, c, d, e))]),
        ],
    )
    if flip is None:
        return None
    return S.NegativeOne if flip else S.One


def hyperbola_sign(conic: Conic) -> Expr:
    """Returns -1 for conics with `b² > a·c`, 1 otherwise.

    | conic                         | value |
    |-------------------------------|-------|
    | hyperbola, crossing line pair | -1    |
    | other conic                   | 1     |

    Multiplying a property by it makes the property directed for hyperbolas, while
    keeping it positive for parabolas. `sign(a·c - b²)` would do the former, but it is 0
    for parabolas.

    Directed properties let ellipses and hyperbolas share their identities. E.g.
    [focal parameter](#conic.focal_parameter) =
    [secondary radius](#central_conic.secondary_radius)² /
    [linear eccentricity](#central_conic.linear_eccentricity) holds for both, while an
    unsigned focal parameter would need a minus sign for hyperbolas.
    """
    a, b, c, *_ = conic_coefficients(conic)
    return Piecewise((-1, b * b > a * c), (1, True))


def focal_axis_direction(conic: Conic) -> PointVector:
    """Returns the ideal point representing the direction of a conic's focal axis.

    The focal axis is also known as the transverse axis.

    Properties:
    - The focal axis is treated as an undirected line; its angle to the horizontal lies
      in the (-π/2, π/2] interval. For the full direction of a parabola, use
      [parabola_direction](#parabola.parabola_direction) instead.
    - Returns `[0, 0, 0]ᵀ` for circles and
      [circular conics](#conic_classes.is_circular), including zero-radius circles.
    - Point conics constructed by
      [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(ellipse) preserve the
      axis direction of the original real or imaginary ellipse.
    - Line pair conics constructed by
      [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(hyperbola) have no
      such property.
    - For crossing lines `l₁` and `l₂`, the focal axis of
      [line_pair_conic](#degenerate_conic.line_pair_conic)(l₁, l₂) and
      [angle_bisector](#line.angle_bisector)(l₁, l₂) point in the same direction.
    - The focal axis of parallel line pairs and double lines is parallel to the lines.

    *Identities*:
    - x² : y² : x·y<br>
      &emsp;= ([focal_eigenvalue](#conic_direction.focal_eigenvalue)(conic) - c)
      : ([focal_eigenvalue](#conic_direction.focal_eigenvalue)(conic) - a) :
      b<br>
      &emsp;= (a - [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)(conic))
      : (c - [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)(conic)) :
      b<br>
      where [x, y, 0]ᵀ = focal_axis_direction(conic)
      ([proof](../src/research/conic_properties/axis_direction_eigenvalue_identities.py))

    *Formula*:
    [research/conic_properties/focus_directrix_eccentricity.py](../src/research/conic_properties/focus_directrix_eccentricity.py)

    *Related research* (trigonometric identities):
    [research/conic_properties/focal_axis_angle_identities.py](../src/research/conic_properties/focal_axis_angle_identities.py)
    """
    a, b, c, *_ = conic_coefficients(conic)
    norm_sign = ConicNormFactor(conic)
    x, y = sqrt_complex(norm_sign * (a - c + 2 * I * b))
    return ideal_point(x, y)


def conjugate_axis_direction(conic: Conic) -> PointVector:
    """Returns the ideal point representing the direction of a conic's conjugate axis.

    It's equivalent to the ideal point on the directrix.

    Properties:
    - The conjugate axis is treated as an undirected line; its angle to the horizontal
      lies in the (0, π] interval.
    - Returns `[0, 0, 0]ᵀ` for circles and
      [circular conics](#conic_classes.is_circular), including zero-radius circles.
    - Point conics constructed by
      [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(ellipse) preserve the
      axis direction of the original real or imaginary ellipse.
    - Line pair conics constructed by
      [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(hyperbola) have no
      such property.

    *Identities*:
    - x² : y² : x·y<br>
      &emsp;= ([conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)(conic) - c)
      : ([conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)(conic) - a) :
      b<br>
      &emsp;= (a - [focal_eigenvalue](#conic_direction.focal_eigenvalue)(conic))
      : (c - [focal_eigenvalue](#conic_direction.focal_eigenvalue)(conic)) :
      b<br>
      where [x, y, 0]ᵀ = conjugate_axis_direction(conic)
      ([proof](../src/research/conic_properties/axis_direction_eigenvalue_identities.py))
    """
    a, b, c, *_ = conic_coefficients(conic)
    norm_sign = ConicNormFactor(conic)
    x, y = sqrt_complex(norm_sign * (a - c + 2 * I * b))
    return ideal_point(-y, x)


def focal_eigenvalue(conic: Conic) -> Expr:
    """Computes the focal axis eigenvalue of a conic's upper left 2×2 block.

    The [focal axis direction](#conic_direction.focal_axis_direction) is a corresponding
    eigenvector. The other eigenvalue is the
    [conjugate eigenvalue](#conic_direction.conjugate_eigenvalue).

    Return value by conic type:

    | conic                              | focal eigenvalue                        |
    |------------------------------------|-----------------------------------------|
    | ellipse, finite point conic        | the one with the smaller absolute value |
    | hyperbola                          | the one with the sign of `det(C)`       |
    | imaginary ellipse                  | the one with the larger absolute value  |
    | crossing lines                     | the positive one                        |
    | circular conics                    | `a = c`                                 |
    | parabola                           | 0                                       |
    | parallel lines, finite double line | 0                                       |
    | ideal point conic                  | 0                                       |
    | conics containing the ideal line   | 0                                       |

    *Identities*:
    - focal_eigenvalue + [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)
      = a + c
    - focal_eigenvalue · [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)
      = a·c - b²
    - focal_eigenvalue · [ConicNormFactor](#conic_direction.ConicNormFactor)(conic) ≥
      [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue) ·
      [ConicNormFactor](#conic_direction.ConicNormFactor)(conic), with equality for
      circular conics and conics containing the ideal line
    - focal_eigenvalue = [quadratic_form](#matrix.quadratic_form)(conic,
      [focal_axis_direction](#conic_direction.focal_axis_direction) /
      |[focal_axis_direction](#conic_direction.focal_axis_direction)|)<br>
      Valid for non-circular conics in this form; or for all conics after multiplying
      both sides by |focal_axis_direction|². See
      [Rayleigh quotient](https://en.wikipedia.org/wiki/Rayleigh_quotient).
    - focal_eigenvalue ≠ 0 iff the conic is [central](#conic_classes.is_central_conic)
    """
    a, b, c, *_ = conic_coefficients(conic)
    norm_sign = ConicNormFactor(conic)
    return (a + c + norm_sign * sqrt(((a - c) ** 2 + 4 * b**2).factor())) / 2


def conjugate_eigenvalue(conic: Conic) -> Expr:
    """Computes the conjugate axis eigenvalue of a conic's upper left 2×2 block.

    The [conjugate axis direction](#conic_direction.conjugate_axis_direction) is a
    corresponding eigenvector. The directrices point in this direction too. The other
    eigenvalue is the [focal eigenvalue](#conic_direction.focal_eigenvalue).

    Return value by conic type:

    | conic                              | conjugate eigenvalue                    |
    |------------------------------------|-----------------------------------------|
    | ellipse, finite point conic        | the one with the larger absolute value  |
    | hyperbola                          | the one with the sign of `-det(C)`      |
    | imaginary ellipse                  | the one with the smaller absolute value |
    | crossing lines                     | the negative one                        |
    | circular conics                    | `a = c`                                 |
    | parabola                           | `a + c`                                 |
    | parallel lines, finite double line | `a + c`                                 |
    | ideal point conic                  | `a + c`                                 |
    | conics containing the ideal line   | 0                                       |

    *Identities*:
    - conjugate_eigenvalue + [focal_eigenvalue](#conic_direction.focal_eigenvalue)
      = a + c
    - conjugate_eigenvalue · [focal_eigenvalue](#conic_direction.focal_eigenvalue)
      = a·c - b²
    - conjugate_eigenvalue · [ConicNormFactor](#conic_direction.ConicNormFactor)(conic)
      ≤ [focal_eigenvalue](#conic_direction.focal_eigenvalue) ·
      [ConicNormFactor](#conic_direction.ConicNormFactor)(conic), with equality for
      circular conics and conics containing the ideal line
    - conjugate_eigenvalue = [quadratic_form](#matrix.quadratic_form)(conic,
      [conjugate_axis_direction](#conic_direction.conjugate_axis_direction) /
      |[conjugate_axis_direction](#conic_direction.conjugate_axis_direction)|)<br>
      Valid for non-circular conics in this form; or for all conics after multiplying
      both sides by |conjugate_axis_direction|². See
      [Rayleigh quotient](https://en.wikipedia.org/wiki/Rayleigh_quotient).
    - conjugate_eigenvalue ≠ 0, unless the conic contains the ideal line (a = b = c = 0)
    """
    a, b, c, *_ = conic_coefficients(conic)
    norm_sign = ConicNormFactor(conic)
    return (a + c - norm_sign * sqrt(((a - c) ** 2 + 4 * b**2).factor())) / 2
