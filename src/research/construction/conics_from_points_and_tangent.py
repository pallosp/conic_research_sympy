#!/usr/bin/env python

"""Derives the conics that go through four points and touch a line `t`.

The conics through `p₁…p₄` form the pencil `λ·g + μ·h`, where `g` and `h` are the line
pairs of `conic_through_points`:

- `g = g₁g₂ᵀ + g₂g₁ᵀ` with the opposite sides `g₁ = p₁×p₂`, `g₂ = p₃×p₄`
- `h = h₁h₂ᵀ + h₂h₁ᵀ` with the opposite sides `h₁ = p₁×p₄`, `h₂ = p₂×p₃`

A conic touches `t` iff `tᵀ·adj(conic)·t = 0`. In the derivation below,
`[t x y] = t·(x×y)` denotes the determinant of `t` and the lines `x` and `y`, and
`[p q r]` the determinant of the points `p`, `q` and `r`.
"""

from itertools import combinations

from sympy import Expr, Matrix, Poly, Symbol, factor, solve, sqrt, symbols

from lib.matrix import quadratic_form
from research.equations import eq, eq_chain
from research.pretty_print import println_indented

t = Matrix(symbols("t_1:4"))
line_names = ("g₁", "g₂", "h₁", "h₂")
lines = [Matrix(symbols(f"{name}_1:4")) for name in line_names]
points = [Matrix(symbols(f"x{i} y{i} z{i}")) for i in range(1, 5)]
point_names = ("p₁", "p₂", "p₃", "p₄")


def named_factors(name: str, value: Expr) -> dict[Expr, Expr]:
    """Maps the expanded `±value` to `±name`."""
    return {value.expand(): Symbol(name), (-value).expand(): -Symbol(name)}


#: Display names of the factors that occur in the derivation.
names: dict[Expr, Expr] = {}
for (x, lx), (y, ly) in combinations(zip(line_names, lines, strict=True), 2):
    names |= named_factors(f"[t {x} {y}]", t.dot(lx.cross(ly)))
for x, px in zip(point_names, points, strict=True):
    names |= named_factors(f"(t·{x})", t.dot(px))
for (x, px), (y, py), (z, pz) in combinations(zip(point_names, points, strict=True), 3):
    names |= named_factors(f"[{x} {y} {z}]", Matrix.hstack(px, py, pz).det())


def named(expr: Expr) -> Expr:
    """Factors `expr` for display as brackets, `(t·pᵢ)` and determinants."""
    return factor(expr).xreplace(names)


lam, mu = symbols("λ μ")
c2, c1, c0, m, n = symbols("c2 c1 c0 m n")
u, v = symbols("u v", positive=True)

print("\nTangency condition of λ·g + μ·h:\n")

g1, g2, h1, h2 = lines
g = g1 * g2.T + g2 * g1.T
h = h1 * h2.T + h2 * h1.T
tangency = Poly(-quadratic_form((lam * g + mu * h).adjugate(), t), lam, mu)
c2_value, c1_value, c0_value = (
    tangency.coeff_monomial(x) for x in (lam**2, lam * mu, mu**2)
)

println_indented(eq(Symbol("-tᵀ·adj(λ·g + μ·h)·t"), Symbol("c₂·λ² + c₁·λ·μ + c₀·μ²")))

u_value, _ = factor(c2_value).as_base_exp()
v_value, _ = factor(c0_value).as_base_exp()
println_indented(eq_chain(c2, u**2, named(c2_value)))
println_indented(eq_chain(c0, v**2, named(c0_value)))

print("Solutions:\n")

for sign in (1, -1):
    println_indented(eq(lam / mu, (-c1 + sign * sqrt(c1**2 - 4 * c2 * c0)) / (2 * c2)))

print("Denesting (-c₁ ± √(c₁² - 4·c₂·c₀))/2 as (√m ± √n)² = m + n ± 2·√(m·n):\n")

# m and n are interchangeable. Like conic.py, call m the one with [t g₁ h₁].
[_, (m_solution, n_solution)] = solve(
    [m + n + c1 / 2, 16 * m * n - (c1**2 - 4 * c2 * c0)], [m, n]
)
m_solution = m_solution.subs(c2, u**2).subs(c0, v**2)
n_solution = n_solution.subs(c2, u**2).subs(c0, v**2)


def substitute(expr: Expr) -> Expr:
    return expr.subs(c1, c1_value).subs(u, u_value).subs(v, v_value)


m_value = factor(substitute(m_solution))
n_value = factor(substitute(n_solution))
println_indented(eq_chain(m, m_solution, named(m_value)))
println_indented(eq_chain(n, n_solution, named(n_value)))

print("Solutions in terms of m and n:\n")

for sign in (1, -1):
    square = (sqrt(m) + sign * sqrt(n)) ** 2
    println_indented(eq_chain(lam / mu, square / c2, square / u**2))

print("The second solution, also valid when u = 0:\n")

plucker = m_solution - n_solution
sqrt_sum = sqrt(m) + sqrt(n)
println_indented(eq(m - n, plucker))
println_indented(
    eq_chain(
        lam / mu,
        (sqrt(m) - sqrt(n)) ** 2 / u**2,
        (m - n) ** 2 / (u**2 * sqrt_sum**2),
        plucker**2 / (u**2 * sqrt_sum**2),
    )
)

print("In terms of the points:\n")

p1, p2, p3, p4 = points
sides = [p1.cross(p2), p3.cross(p4), p1.cross(p4), p2.cross(p3)]


def substitute_points(expr: Expr) -> Expr:
    for line, side in zip(lines, sides, strict=True):
        for k in range(3):
            expr = expr.subs(line[k], side[k])
    return expr


println_indented(eq(m, named(substitute_points(m_value))))
println_indented(eq(n, named(substitute_points(n_value))))

print("Discriminant:\n")

println_indented(eq(Symbol("c₁² - 4·c₂·c₀"), 16 * m * n))
