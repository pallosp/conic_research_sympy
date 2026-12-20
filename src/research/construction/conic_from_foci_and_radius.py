#!/usr/bin/env python

from typing import TYPE_CHECKING, cast

from sympy import Abs, Eq, Expr, Symbol, symbols

from lib.conic import conic_from_poly
from lib.distance import point_point_distance
from research.equations import ExprEq, eq, mul_eq, sub_eq
from research.pretty_print import println_indented

if TYPE_CHECKING:
    from lib.type_aliases import Conic

cx, cy = symbols("cx cy", real=True)  # center
focus = symbols("fx fy")
dx, dy = symbols("dx dy", real=True)  # center -> focus vector
focus1 = (cx + dx, cy + dy)
focus2 = (cx - dx, cy - dy)
radius = Symbol("r", real=True)  # center-vertex distance


def compute_conic_from_foci_and_radius(
    focus1: tuple[Expr, Expr],
    focus2: tuple[Expr, Expr],
    radius: Expr,
    conic_type: str,
) -> Conic:
    assert conic_type in ("Ellipse", "Hyperbola")

    print(f"{conic_type} equation from focal points and radius:\n")

    d1, d2 = symbols("d1 d2", real=True)
    conic_eq = eq(
        radius,
        (d1 + d2) / 2 if conic_type == "Ellipse" else Abs(d1 - d2) / 2,
    )
    println_indented(conic_eq)

    conic_eq = mul_eq(conic_eq, conic_eq)
    println_indented(conic_eq)

    conic_eq = sub_eq(conic_eq, (d1**2 + d2**2) / 4)
    conic_eq = eq(conic_eq.lhs, conic_eq.rhs.simplify())
    println_indented(conic_eq)

    conic_eq = mul_eq(conic_eq, conic_eq)
    conic_eq = sub_eq(conic_eq, conic_eq.rhs)
    println_indented(conic_eq)

    print("Substitute d₁ and d₂ with the actual distances, and collect x and y.\n")

    x, y = symbols("x y")
    point_on_hyperbola = (x, y)
    dist_focus1 = point_point_distance(focus1, point_on_hyperbola)
    dist_focus2 = point_point_distance(focus2, point_on_hyperbola)
    conic_eq = cast("ExprEq", conic_eq.subs(d1, dist_focus1).subs(d2, dist_focus2))
    conic_eq = eq(conic_eq.lhs.expand().collect((x, y)), 0)
    println_indented(conic_eq)

    print("In matrix form:\n")

    conic_matrix = conic_from_poly(conic_eq.lhs)
    println_indented(conic_matrix)
    return conic_matrix


ellipse = compute_conic_from_foci_and_radius(focus1, focus2, radius, "Ellipse")

print(f"{'-' * 135}\n")

hyperbola = compute_conic_from_foci_and_radius(focus1, focus2, radius, "Hyperbola")

print(f"{'-' * 135}\n")

print("They are the same:\n")

println_indented(
    Eq(
        Symbol("ellipse-matrix") - Symbol("hyperbola-matrix"),
        ellipse - hyperbola,
        evaluate=False,
    ),
)

assert ellipse == hyperbola
