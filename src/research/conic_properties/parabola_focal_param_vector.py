#!/usr/bin/env python

from sympy import Matrix, factor, rem, sqrt, symbols

from lib.matrix import conic_matrix
from lib.parabola import parabola_direction, parabola_focal_parameter
from research.pretty_print import println_indented

print("\nParabola focal parameter vector (focus → directrix):\n")

a, b, c, d, e, f = symbols("a:f", real=True)
parabola = conic_matrix(a, b, c, d, e, f)

# Points from the directrix toward the focus.
direction = Matrix(parabola_direction(parabola)[:2])
norm_square = direction.dot(direction)

# |direction|² = -(a + c)·det, because a·c - b² = 0 for parabolas.
assert rem(norm_square + (a + c) * parabola.det(), a * c - b * b, a) == 0
det = -norm_square / (a + c)

focal_param_square = (parabola_focal_parameter(parabola) ** 2).subs(parabola.det(), det)
scale = sqrt(factor(focal_param_square / norm_square))

println_indented((-direction * scale).applyfunc(factor))
