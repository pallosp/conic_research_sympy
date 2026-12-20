#!/usr/bin/env python

from typing import TYPE_CHECKING

from sympy import Abs, Expr, Symbol, expand, sign, sqrt, symbols

from lib.central_conic import linear_eccentricity, primary_radius
from lib.conic import projective_conic_center
from lib.conic_direction import ConicNormFactor
from lib.distance import point_line_distance
from lib.matrix import conic_matrix
from lib.parabola import parabola_directrix, parabola_focus
from research.pretty_print import HORIZONTAL_LINE, println_indented

if TYPE_CHECKING:
    from lib.type_aliases import Conic

print("\nParabola focal parameter (focus-directrix distance):\n")

a, b, c, d, e, f = symbols("a:f", real=True)
det = Symbol("det", nonzero=True)
parabola = conic_matrix(a, b, c, d, e, f)
parabola_det = parabola.det().subs(b * b, a * c)

parabola_fp = (
    point_line_distance(parabola_focus(parabola), parabola_directrix(parabola))
    .subs(b * b, a * c)
    .factor()
    .subs(b * b, a * c)
    .factor()
)

# Take the absolute value
parabola_fp = sqrt(parabola_fp**2)

println_indented(parabola_fp.subs(parabola_det, det))

print("Alternative form:\n")

cx, cy, _ = projective_conic_center(parabola).flat()
parabola_fp = parabola_fp.subs(parabola_det, -(cx**2 + cy**2) / (a + c)).simplify()

println_indented(parabola_fp)

print(HORIZONTAL_LINE + "\n")


def _simplify_focal_param(conic: Conic, focal_param: Expr, abs_disc: Expr) -> Expr:
    """Simplifies a central conic's focal parameter formula.

    `conic` must be built from the module-level `a`, ..., `f` symbols.
    `abs_disc` is the value of `|b² - ac|`.
    """
    disc_factorized = (
        (sign(det) * sqrt((a - c) ** 2 + 4 * b**2) + a + c)
        * (sign(det) * sqrt((a - c) ** 2 + 4 * b**2) - a - c)
        / 4
    )
    assert disc_factorized.expand() == b * b - a * c

    return (
        focal_param.subs(conic.det(), det)
        .subs(ConicNormFactor(conic), sign(det))
        .subs(Abs(b * b - a * c), abs_disc)
        .subs(b * b - a * c, disc_factorized)
        .subs(Abs(det), det * sign(det))
        .simplify()
    )


def hyperbola_focal_param(conic: Conic) -> Expr:
    """Computes a hyperbola's focal parameter.

    `conic` must be built from the module-level `a`, ..., `f` symbols.

    hyperbola point order:
      center | directrix | vertex | focus
      C ... D ... V ... F

    linecc = F - C
    r = V - C
    ecc = (V - F) / (D - V)
    ecc = linecc / r

    V - F = r - linecc
    D - V = (r - linecc) / ecc

    focal parameter
      = D - F                         (directed, like for ellipses)
      = (D - V) + (V - F)
      = (r - linecc) * (1 / ecc + 1)
      = (r - linecc) * (r / linecc + 1)
      = (r**2 - linecc**2) / linecc
    """
    linecc = linear_eccentricity(conic)
    r = primary_radius(conic)
    focal_param = (r**2 - linecc**2) / linecc
    return _simplify_focal_param(conic, focal_param, b * b - a * c)


def ellipse_focal_param(conic: Conic) -> Expr:
    """Computes an ellipse's focal parameter.

    `conic` must be built from the module-level `a`, ..., `f` symbols.

    ellipse point order:
      center | focus | vertex | directrix
      C ... F ... V ... D

    linecc = F - C
    r = V - C
    ecc = (V - F) / (D - V)
    ecc = linecc / r

    V - F = r - linecc
    D - V = (r - linecc) / ecc

    focal parameter
      = D - F
      = (D - V) + (V - F)
      = (r - linecc) * (1 + 1 / ecc)
      = (r - linecc) * (1 + r / linecc)
      = (r² - linecc²) / linecc

    For imaginary ellipses r is imaginary, making D - F negative: the center
    lies between the focus and the directrix.
    """
    linecc = linear_eccentricity(conic)
    r = primary_radius(conic)
    focal_param = (r**2 - linecc**2) / linecc
    return _simplify_focal_param(conic, focal_param, a * c - b * b)


generic_conic = conic_matrix(a, b, c, d, e, f)

print("Hyperbola focal parameter:\n")

hyperbola_formula = hyperbola_focal_param(generic_conic)
println_indented(hyperbola_formula)

print("Ellipse focal parameter:\n")

ellipse_formula = ellipse_focal_param(generic_conic)
println_indented(ellipse_formula)

assert hyperbola_formula.equals(-ellipse_formula)
print("The hyperbola formula is the negated ellipse formula.\n")

print("The ellipse formula is positive for real ellipses and negative for imaginary")
print("ellipses. Multiplied by sign(a·c - b²), it covers hyperbolas too.\n")

print("At parabolas sign(a·c - b²) = 0, while the focal parameter jumps between the")
print("ellipses' positive and the hyperbolas' negative values. To keep parabolas")
print("positive, use Piecewise((-1, b² > a·c), (1, True)) instead.\n")

print(
    "The ellipse formula even works for parabolas, where the zero factors cancel out:\n"
)

parabola_formula = (
    ellipse_formula.subs(b * b, a * c)
    .subs(det, -(cx**2 + cy**2) / (a + c))
    .factor(deep=True)
    # Identity that steers simplify() towards cancelling the |a+c| factors
    .subs(Abs(a + c), (a + c) ** 2 / Abs(a + c))
    .simplify()
    .factor()
    # -(a+c)*det = cx²+cy² ≠ 0
    #  => a+c ≠ 0
    #  => |√(a+c) * √(1/(a+c))| = 1
    .subs(Abs(sqrt(a + c) * sqrt(1 / (a + c))), 1)
    .subs(expand(cx**2), cx**2)
    # Same sign convention as in the alternative form above
    .subs(expand(cy**2), (-cy) ** 2)
)

println_indented(parabola_formula)

assert parabola_formula == parabola_fp
