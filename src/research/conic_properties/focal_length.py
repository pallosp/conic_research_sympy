#!/usr/bin/env python

from sympy import Abs, Eq, Symbol, factor, sign, symbols

from lib.conic import eccentricity, focal_parameter
from lib.conic_direction import ConicNormFactor, conjugate_eigenvalue, hyperbola_sign
from lib.matrix import conic_matrix
from lib.parabola import parabola_focal_length
from research.pretty_print import println_indented

a, b, c, d, e, f = symbols("a:f", real=True)
conic = conic_matrix(a, b, c, d, e, f)

print("\nConic focal length (focus-vertex distance):\n")

fp = focal_parameter(conic)
ecc = eccentricity(conic)
# eccentricity = focal_length / (focal_param - focal_length)
fl = fp * ecc / (ecc + 1)

det = Symbol("det", real=True)
conj_eig = Symbol("lambda_conj", real=True)
norm_sign = Symbol("norm_sign", nonzero=True)
# -1 for hyperbolas, 1 for ellipses and parabolas
hyperbola_sign_symbol = Symbol("hyperbola_sign", nonzero=True)

fl = (
    fl.subs(hyperbola_sign(conic), hyperbola_sign_symbol)
    .subs(conjugate_eigenvalue(conic), conj_eig)
    .subs(ConicNormFactor(conic), norm_sign)
    .subs(conic.det(), det)
    .subs(hyperbola_sign_symbol * norm_sign, hyperbola_sign_symbol / norm_sign)
    .factor()
)

println_indented(fl)

print("Simplified formula for parabolas:\n")

fl = (
    fl.subs(hyperbola_sign_symbol, 1)
    .subs(conj_eig, a + c)
    .subs(norm_sign, -sign(a + c))
    .subs(b * b, a * c)
    .subs((a + c) * sign(a + c), Abs(a + c))
)
fl = factor(fl, deep=True)

println_indented(Eq(Symbol("focal_length"), fl))

# Cross-check with parabola_focal_length() using sign(det) = -sign(a + c)
apc_sign = Symbol("apc_sign", nonzero=True)
parabola_fl = parabola_focal_length(conic).subs(conic.det(), det)
assert (fl**2).subs(Abs(det), -det * apc_sign).subs(
    Abs(a + c), apc_sign * (a + c)
).subs(apc_sign**2, 1) == parabola_fl**2
