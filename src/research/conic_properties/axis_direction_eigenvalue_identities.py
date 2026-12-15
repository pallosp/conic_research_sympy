#!/usr/bin/env python

"""Proves proportions between the axis directions and the eigenvalues of a conic.

For example:

    x² : y² : x·y
        = λ_focal - c : λ_focal - a : b
        = a - λ_conjugate : c - λ_conjugate : b

where [x, y, 0]ᵀ = focal_axis_direction(conic), λ_focal = focal_eigenvalue(conic),
λ_conjugate = conjugate_eigenvalue(conic), and a, b, c are the coefficients of the
conic's upper left 2×2 block [[a, b], [b, c]].
"""

from sympy import Eq, I, Matrix, solve, symbols

from lib.conic_direction import ConicNormFactor, focal_eigenvalue
from lib.matrix import conic_matrix
from research.pretty_print import println_indented

a, b, c, d, e, f = symbols("a:f", real=True)
x, y, eigen_focal, eigen_conjugate = symbols("x y λ_focal λ_conjugate", real=True)

focal_direction_coordinate_products = Matrix([x**2, y**2, x * y])


def compute_focal_direction_coordinate_products(norm_sign: int) -> Matrix:
    """Expresses x², y² and x·y with a, b, c and λ_focal.

    Assumes ConicNormFactor(conic) = norm_sign.
    """
    print(f"\nWhen ConicNormFactor = {norm_sign}:\n")

    # Express a and b with the focal axis direction (x, y). focal_axis_direction
    # computes it as sqrt_complex(norm_sign·(a - c + 2·i·b)), so its square is:
    direction_squared = Eq((x + I * y) ** 2, norm_sign * (a - c + 2 * I * b))
    println_indented(direction_squared)
    solution = solve(direction_squared, [a, b])
    a_value, b_value = solution[a], solution[b]
    println_indented(Eq(a, a_value))
    println_indented(Eq(b, b_value))

    # Substitute them into the focal eigenvalue.
    conic = conic_matrix(a_value, b_value, c, d, e, f)
    eigen_focal_value = focal_eigenvalue(conic).subs(ConicNormFactor(conic), norm_sign)
    println_indented(Eq(eigen_focal, eigen_focal_value))

    # Solve the three equations above for x², y² and x·y.
    products = solve(
        Eq(Matrix([a, b, eigen_focal]), Matrix([a_value, b_value, eigen_focal_value])),
        focal_direction_coordinate_products.flat(),
    )
    product_values = Matrix(
        [products[p] for p in focal_direction_coordinate_products.flat()]
    )
    println_indented(Eq(focal_direction_coordinate_products, product_values))
    return product_values


# The two cases differ only in sign, so they give the same ratios.
ratios_with_focal_eigenvalue = compute_focal_direction_coordinate_products(1)
assert compute_focal_direction_coordinate_products(-1) == -ratios_with_focal_eigenvalue


def format_as_ratio(v: Matrix) -> str:
    """Formats a vector as a ratio, e.g. x² : y² : x·y."""
    return " : ".join(map(str, v.flat())).replace("**2", "²").replace("*", "·")


print("Hence, in either case:\n")
print(
    f"  {format_as_ratio(focal_direction_coordinate_products)}"
    f" = {format_as_ratio(ratios_with_focal_eigenvalue)}\n"
)

# λ_focal + λ_conjugate = a + c
# (see the Identities of focal_eigenvalue in lib/conic_direction.py)
ratios_with_conjugate_eigenvalue = ratios_with_focal_eigenvalue.subs(
    eigen_focal, a + c - eigen_conjugate
)
print(f"Substituting {eigen_focal} = {a + c - eigen_conjugate}:\n")
print(
    f"  {format_as_ratio(focal_direction_coordinate_products)}"
    f" = {format_as_ratio(ratios_with_conjugate_eigenvalue)}\n"
)


def reorder(v: Matrix) -> Matrix:
    """Maps (b, a, -c) to (a, b, c)."""
    return Matrix([v[1], v[0], -v[2]])


# conjugate_axis_direction computes (x_conjugate, y_conjugate) = (-y, x). Applying
# reorder to both sides of a proportion, and negating one side, keeps the proportion.
x_conjugate, y_conjugate = symbols("x_conjugate y_conjugate", real=True)
conjugate_direction_coordinate_products = (
    reorder(focal_direction_coordinate_products)
    .subs(x, y_conjugate)
    .subs(y, -x_conjugate)
)

print("Substituting x = y_conjugate, y = -x_conjugate, and reordering:\n")
print(f"  {format_as_ratio(conjugate_direction_coordinate_products)}")
print(f"    = {format_as_ratio(-reorder(ratios_with_conjugate_eigenvalue))}")
print(f"    = {format_as_ratio(-reorder(ratios_with_focal_eigenvalue))}\n")
