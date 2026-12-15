#!/usr/bin/env python

from sympy import Abs, Symbol, cancel, diag, expand, sqrt, symbols

from lib.central_conic import center_directrix_distance
from lib.conic import polar_line
from lib.conic_direction import ConicNormFactor, focal_eigenvalue
from lib.degenerate_conic import line_pair_conic
from lib.line import offset_line
from lib.matrix import conic_matrix
from research.equations import eq_chain
from research.pretty_print import println_indented

# The derivation applies to central conics other than circles. For crossing line pairs
# and point conics the center-directrix distance is 0, and the result is the conjugate
# axis counted twice.
a, b, c, d, e, f = symbols("a:f", real=True)
conic = conic_matrix(a, b, c, d, e, f)
det = conic.det()
norm_sign = ConicNormFactor(conic)

# λ_focal and λ_conj are the focal and conjugate eigenvalues of the upper left 2×2
# block of C:
#
#   λ_focal + λ_conj = a + c
#   λ_focal·λ_conj = a·c - b²
focal_eigen, conj_eigen = symbols("λ_focal λ_conj", real=True)

# [x, y, 0] is the focal axis direction. It's scaled so that the equations below hold
# exactly, not just up to a common factor (see axis_direction_eigenvalue_identities.py).
#
#   x² = λ_focal - c
#   y² = λ_focal - a
#   x·y = b
x, y = symbols("x y", real=True)

# The polar of the ideal point at the focal axis direction is the conjugate axis.
conj_axis = polar_line(conic, (x, y, 0))

cdd = center_directrix_distance(conic)
directrix_1 = offset_line(conj_axis, cdd)
directrix_2 = offset_line(conj_axis, -cdd)

directrix_pair = (
    line_pair_conic(directrix_1, directrix_2)
    .subs(focal_eigenvalue(conic), focal_eigen)
    # conj_axis = C·[x, y, 0]ᵀ, so its first two coordinates are
    # [[a, b], [b, c]]·[x, y] = λ_focal·[x, y], an eigenvector equation
    .subs(conj_axis[0] ** 2 + conj_axis[1] ** 2, focal_eigen**2 * (x**2 + y**2))
    # x² + y² = (λ_focal - c) + (λ_focal - a) = 2·λ_focal - a - c
    #         = ConicNormFactor·√((a-c)² + 4b²)
    .subs(x**2 + y**2, norm_sign * sqrt((a - c) ** 2 + 4 * b**2))
    # |det| = ConicNormFactor·det, see rule 1 in the ConicNormFactor docstring
    .subs(Abs(det), norm_sign * det)
    .applyfunc(expand)
    .subs(x * x, focal_eigen - c)
    .subs(y * y, focal_eigen - a)
    .subs(x * y, b)
)

# Use the a·c - b² = λ_focal·λ_conj identity, and divide by the common λ_focal factor
directrix_pair = (
    (directrix_pair / focal_eigen)
    .subs(focal_eigen, (a * c - b**2) / conj_eigen)
    .applyfunc(cancel)
)

formula = conic * diag(1, 1, 0) * conic - conj_eigen * conic
assert directrix_pair == formula.applyfunc(expand)

print("\nDirectrix pair of the conic C, where λ_conj is the eigenvalue of the upper")
print("left 2×2 block of C that corresponds to the conjugate axis direction.\n")
println_indented(
    eq_chain(
        Symbol("directrix pair"),
        directrix_pair,
        Symbol("C·diag(1, 1, 0)·C - λ_conj·C"),
    )
)
