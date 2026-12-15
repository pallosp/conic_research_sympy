#!/usr/bin/env python

"""Computes how to express the trigonometric functions of the focal axis angle
from a conic matrix.

The starting point is the formula in focus_directrix_eccentricity.py:

    θ = atan2(2 * b * sign(det), (a - c) * sign(det)) / 2
"""

from sympy import Abs, Eq, Symbol, atan2, cos, sign, sin, symbols, together

from research.pretty_print import println_indented

a, b, c, theta = symbols("a:c theta", real=True)
det = Symbol("det", real=True, nonzero=True)

print("\nFocal axis direction of non-degenerate, non-circular conics:\n")

angle = atan2(2 * b * sign(det), (a - c) * sign(det)) / 2
println_indented(Eq(theta, angle))

print("Identities:\n")

println_indented(Eq(cos(theta * 2), cos(angle * 2).subs(det / Abs(det), sign(det))))
println_indented(Eq(sin(theta * 2), sin(angle * 2).subs(det / Abs(det), sign(det))))

# cos²(θ) = (1 + cos(2θ)) / 2
cos_angle_square = together((1 + cos(angle * 2)) / 2).subs(det / Abs(det), sign(det))
println_indented(Eq(cos(theta) ** 2, cos_angle_square))

# sin²(θ) = (1 - cos(2θ)) / 2
sin_angle_square = together((1 - cos(angle * 2)) / 2).subs(det / Abs(det), sign(det))
println_indented(Eq(sin(theta) ** 2, sin_angle_square))
