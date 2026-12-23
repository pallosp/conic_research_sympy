#!/usr/bin/env python

from itertools import product
from typing import TYPE_CHECKING

from sympy import (
    Abs,
    Dummy,
    Expr,
    I,
    MatrixBase,
    Ne,
    Symbol,
    cos,
    exp,
    expand_complex,
    factor,
    gcd,
    log,
    sin,
    sqrt,
    symbols,
)
from sympy.abc import x, y

from lib.conic import conic_from_poly, ideal_points
from lib.conic_direction import ConicNormFactor
from lib.hyperbola import asymptote_focal_axis_angle
from lib.intersection import conic_x_line
from lib.line import IDEAL_LINE
from lib.matrix import conic_coefficients, conic_matrix, is_nonzero_multiple
from lib.point import ideal_point
from lib.transform import rotate, transform_point
from research.equations import eq_chain
from research.pretty_print import HORIZONTAL_LINE, println_indented

if TYPE_CHECKING:
    from lib.type_aliases import Conic


def normalize(point: MatrixBase) -> MatrixBase:
    """Divides out the common factor of the coordinates."""
    return (point / gcd(point.flat())).applyfunc(factor)


################################################################################
# Intersection with the ideal line
################################################################################

print()
print("Ideal points on a conic:")
print()

println_indented(conic_x_line(conic_matrix(*symbols("a:f")), IDEAL_LINE))

print("Potential pivot_column_and_row expansions based on the coefficients' signs:")
print()

shown = set()
for a_hint, b_hint, c_hint in product(
    [{"zero": True}, {"nonzero": True}],
    [{"negative": True}, {"zero": True}, {"positive": True}],
    [{"zero": True}, {"nonzero": True}],
):
    a = Symbol("a", **a_hint)
    b = Symbol("b", **b_hint)
    c = Symbol("c", **c_hint)
    if a.equals(0) and b.equals(0) and c.equals(0):
        continue
    points = conic_x_line(conic_matrix(a, b, c, *symbols("d:f")), IDEAL_LINE)
    if str(points) not in shown:
        shown.add(str(points))
        println_indented(points)

################################################################################
# Formula based on focal axis angle and radii
################################################################################

print(HORIZONTAL_LINE)
print()
print("Radius and focal axis angle based formula:")
print()

r1, r2, lin_ecc, axis_angle = symbols("r1 r2 l alpha")

# Asymptote-axis angle; see ./asymptote_angle.py
cos_aa_angle = r1 / lin_ecc
sin_aa_angle = I * r2 / lin_ecc

# First ideal point angle: axis_angle + aa_angle
ideal_point_1 = ideal_point(
    cos(axis_angle) * cos_aa_angle - sin(axis_angle) * sin_aa_angle,
    cos(axis_angle) * sin_aa_angle + sin(axis_angle) * cos_aa_angle,
)

# Second ideal point angle: axis_angle - aa_angle
ideal_point_2 = ideal_point_1.subs(sin_aa_angle, -sin_aa_angle)

println_indented((normalize(ideal_point_1), normalize(ideal_point_2)))

################################################################################
# Branch-free, asymptote direction based formula
################################################################################

print(HORIZONTAL_LINE)
print()
print("Branch-free, asymptote direction based formula with complex coordinates:")
print()

conic = conic_matrix(*symbols("a:f", real=True))

# The names set SymPy's term order, which the rewrites below rely on: with the focal
# eigenvalue sorting after the conjugate one, the simplification stalls.
conj_eig = Symbol("lambda^-", real=True)
focal_eig = Symbol("lambda^+", real=True)


def ideal_points_from_asymptotes(conic: Conic) -> tuple[MatrixBase, MatrixBase]:
    """Rotates the focal axis direction by the ± asymptote-axis angle.

    The intermediate expressions are written with the eigenvalues `focal_eig` and
    `conj_eig` of the conic's quadratic part. They cancel out in the result.
    """
    a, b, c, *_ = conic_coefficients(conic)
    eigen_diff_square = (a - c) ** 2 + 4 * b**2
    norm = ConicNormFactor(conic)

    # Same as `focal_axis_direction(conic)`, but expressed with trigonometric
    # functions (`cos(atan2(2b, a-c)/2)`) instead of `Piecewise`, which breaks
    # `gcd` and `simplify` ("Piecewise generators do not make sense").
    axis_dir = ideal_point(*sqrt(norm * (a - c + 2 * I * b)).simplify().as_real_imag())
    angle = asymptote_focal_axis_angle(conic)

    def eliminate_trig(coord: Expr) -> Expr:
        return (
            coord.subs(norm, (focal_eig - conj_eig) / Abs(focal_eig - conj_eig))
            .subs(eigen_diff_square.expand(), (focal_eig - conj_eig) ** 2)
            .together(deep=True)
            .subs(a + c, focal_eig + conj_eig)
            .rewrite(log)
            .together(deep=True)
            .subs(eigen_diff_square, (focal_eig - conj_eig) ** 2)
            .rewrite(exp)
            .simplify()
        )

    positive_eigen_diff = Dummy(positive=True)
    sqrt_focal_eig, sqrt_minus_conj_eig = symbols("sfe smce")
    ret = []
    for rotation in rotate(angle), rotate(-angle):
        point = (
            transform_point(axis_dir, rotation)
            .applyfunc(eliminate_trig)
            # C and -C are the same conic, and negating C negates both eigenvalues,
            # so w.l.o.g. we can assume λ_f > λ_c. The substitution below sets
            # ConicNormFactor to 1 and splits √(x / (λ_f - λ_c)) to √x / √(λ_f - λ_c).
            .subs(focal_eig - conj_eig, positive_eigen_diff)
            .subs(positive_eigen_diff, focal_eig - conj_eig)
        )

        # Express the coordinates as polynomials of sqrt(λ_f) and sqrt(-λ_c) so that
        # normalize() can find the greatest common factor.
        point = (
            point.subs(sqrt(focal_eig), sqrt_focal_eig)
            .subs(focal_eig, sqrt_focal_eig**2)
            .subs(sqrt(-conj_eig), sqrt_minus_conj_eig)
            .subs(conj_eig, -(sqrt_minus_conj_eig**2))
        )
        point = (
            normalize(point)
            # √x·√y = √(xy) unless x, y < 0, which λ_f > λ_c excludes. λ_f·λ_c = ac - b²
            .subs(sqrt_focal_eig * sqrt_minus_conj_eig, sqrt(b * b - a * c))
            .subs(sqrt_focal_eig**2, focal_eig)
            .subs(sqrt_minus_conj_eig**2, -conj_eig)
            # λ_f + λ_c = a + c
            .subs(focal_eig, a + c - conj_eig)
            .expand()
        )
        ret.append(point)

    return ret[0], ret[1]


ip_formulae = ideal_points_from_asymptotes(conic)

println_indented(ip_formulae)

# Negating the conic swaps the formulas, so assuming λ_f > λ_c loses no generality
a, b, c = symbols("a:c", real=True)
negated = tuple(f.subs(a, -a).subs(b, -b).subs(c, -c) for f in ip_formulae)
assert negated == (ip_formulae[1], ip_formulae[0])

print("Verification for concrete conics:")
print()

conics = [
    conic_from_poly(x * x - y * y - 1),
    conic_from_poly(x * x - y * y + 1),
    conic_from_poly(x * y - 1),
    conic_from_poly(x * y + 1),
    conic_from_poly(2 * x * x + y * y - 1),
    conic_from_poly(2 * x * x + y * y + 1),
    conic_from_poly(x * x - y),
    conic_from_poly(x * x + 2 * y * y - 1),
    conic_from_poly(x * x - x * y - 1),
]

for conic_example in conics:
    ip1 = ideal_points(conic_example)
    ip2 = tuple(
        expand_complex(f.subs(zip(conic.flat(), conic_example.flat(), strict=True)))
        for f in ip_formulae
    )
    assert any(is_nonzero_multiple(ip1[0], p) for p in ip2)
    assert any(is_nonzero_multiple(ip1[1], p) for p in ip2)
    println_indented(eq_chain(ip1, ip2))

print("The formula breaks down for circles:")
print()

circle = conic_from_poly(x * x + y * y - 1)
ip1 = ideal_points(circle)
ip2 = tuple(
    expand_complex(f.subs(zip(conic.flat(), circle.flat(), strict=True)))
    for f in ip_formulae
)
println_indented(Ne(ip1, ip2, evaluate=False))
