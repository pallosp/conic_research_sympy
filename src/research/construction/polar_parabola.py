#!/usr/bin/env python

from sympy import Function, cancel, factor, symbols, together

from lib.matrix import conic_matrix
from lib.parabola import parabola_focal_param_vector, parabola_focus
from lib.point import ideal_point, point_to_xy
from lib.transform import homography_from_samples
from research.equations import eq_chain
from research.pretty_print import println_indented

print("\nPolar matrix of a parabola:\n")

fx, fy = symbols("focus.x focus.y")  # focus
fpx, fpy = symbols("focal_param.x focal_param.y")  # focus->directrix vector

ideal = ideal_point(-fpx, -fpy)
vertex = (fx + fpx / 2, fy + fpy / 2)
latus_rectum_p1 = (fx + fpy, fy - fpx)
latus_rectum_p2 = (fx - fpy, fy + fpx)

# Angles 0, π/2, π and -π/2 map to the ideal point, a latus rectum endpoint, the vertex
# and the other latus rectum endpoint.
circle_points = ((1, 0), (0, 1), (-1, 0), (0, -1))
parabola_points = (ideal, latus_rectum_p1, vertex, latus_rectum_p2)

polar_parabola = homography_from_samples(circle_points, parabola_points)
polar_parabola = (polar_parabola / polar_parabola[8]).applyfunc(cancel)

println_indented(polar_parabola)

a, b, c, d, e, f = symbols("a:f", real=True)
A, B, C, D, E = symbols("A:E")
parabola = conic_matrix(a, b, c, d, e, f)
adjugate = conic_matrix(A, B, C, D, E, 0)

substitutions = list(zip(parabola.adjugate(), adjugate, strict=True))
focus = point_to_xy(
    parabola_focus(parabola).applyfunc(together).subs(substitutions).applyfunc(factor)
)

print("Focus:\n")
println_indented(focus)

focal_param_vector = tuple(parabola_focal_param_vector(parabola).subs(substitutions))

print("Focal parameter vector (focus → directrix):\n")
println_indented(focal_param_vector)

print("where\n")
println_indented(eq_chain(Function("adj")(parabola), adjugate))
