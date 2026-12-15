#!/usr/bin/env python

"""Proves a proportion between the focal axis direction and the focal eigenvalue.

    x² : y² : x·y = λ - c : λ - a : b

where [x, y, 0]ᵀ = focal_axis_direction(conic), λ = focal_eigenvalue(conic), and
a, b, c are the coefficients of the conic's upper left 2×2 block [[a, b], [b, c]].
"""

from sympy import Eq, I, Matrix, solve, symbols

from lib.conic_direction import ConicNormFactor, focal_eigenvalue
from lib.matrix import conic_matrix
from research.pretty_print import println_indented

a, b, c, d, e, f, x, y, focal_eigen = symbols("a:f x y λ", real=True)
ratios = Matrix([focal_eigen - c, focal_eigen - a, b])

for norm_sign in (1, -1):
    print(f"\nWhen ConicNormFactor = {norm_sign}:\n")

    # Express a and b with the focal axis direction (x, y). focal_axis_direction
    # computes it as sqrt_complex(norm_sign·(a - c + 2·i·b)), so its square is:
    direction_squared = Eq((x + I * y) ** 2, norm_sign * (a - c + 2 * I * b))
    println_indented(direction_squared)
    [solution] = solve(direction_squared, [a, b], dict=True)
    a_value, b_value = solution[a], solution[b]
    println_indented(Eq(a, a_value))
    println_indented(Eq(b, b_value))

    # Substitute them into the focal eigenvalue. It doesn't depend on d, e, f;
    # they only complete the conic matrix.
    conic = conic_matrix(a_value, b_value, c, d, e, f)
    focal_eigen_value = focal_eigenvalue(conic).subs(ConicNormFactor(conic), norm_sign)
    println_indented(Eq(focal_eigen, focal_eigen_value))

    # Compare the ratios.
    ratio_values = (
        ratios.subs(focal_eigen, focal_eigen_value)
        .subs(a, a_value)
        .subs(b, b_value)
        .expand()
    )
    assert ratio_values == norm_sign * Matrix([x**2, y**2, x * y])
    println_indented(Eq(ratios, ratio_values))

print("Hence, in either case:\n")
print("  x² : y² : x·y = λ - c : λ - a : b\n")
