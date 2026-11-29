#!/usr/bin/env python

from sympy import Symbol, sign, symbols

from lib.central_conic import linear_eccentricity, primary_radius
from lib.conic_direction import ConicNormFactor
from lib.matrix import conic_matrix
from research.pretty_print import println_indented

# r: primary radius (center-vertex distance)
# le: linear eccentricity (center-focus distance)
# cd: center-directrix distance
# ecc: eccentricity
#
# Ellipse:
#   near vertex:  r - le = ecc·(cd - r)
#   far vertex:   r + le = ecc·(cd + r)
#   sum / 2:      r = ecc·cd  =>  cd = r/ecc
#
# Hyperbola:
#   near vertex:     le - r = ecc·(r - cd)
#   far vertex:      le + r = ecc·(r + cd)
#   difference / 2:  r = ecc·cd  =>  cd = r/ecc
#
# Since ecc = le/r, cd = r²/le. It is signed: negative for imaginary ellipses,
# whose directrix and corresponding focus lie on opposite sides of the center.

a, b, c, d, e, f = symbols("a:f", real=True)
conic = conic_matrix(a, b, c, d, e, f)

print("\nCenter-directrix distance of a normalized conic (det ≥ 0):\n")

normalized_det = Symbol("det", nonnegative=True)
normalized_cd = (
    (primary_radius(conic) ** 2 / linear_eccentricity(conic))
    .subs(conic.det(), normalized_det)
    .subs(ConicNormFactor(conic), 1)
    .rewrite(sign)  # |x|/x = sign(x)
    .together()
)

println_indented(normalized_cd)

print("General formula:\n")

# Scaling the conic by its norm factor k = sign(det) leaves the distance
# unchanged and makes it normalized: det(k·C) = k³·det = |det|.
det = Symbol("det")
norm_sign = ConicNormFactor(conic)
cd = normalized_cd.subs(
    {a: norm_sign * a, b: norm_sign * b, c: norm_sign * c, normalized_det: abs(det)},
    simultaneous=True,
).collect(norm_sign)

println_indented(cd)

print("For a·c - b² ≠ 0, 1/sign(a·c - b²) = sign(a·c - b²), so the sign can move")
print("to the numerator. There sign(a·c - b²) would turn the parabola's zoo into nan,")
print("but Piecewise((-1, b² > a·c), (1, True)) keeps it, as it is 1 for parabolas.\n")
