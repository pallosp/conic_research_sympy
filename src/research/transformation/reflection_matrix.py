#!/usr/bin/env python3

from typing import TYPE_CHECKING

from sympy import Expr, Matrix, factor, pprint, symbols

from lib.point import perpendicular_foot, point_to_xy
from lib.transform import homography_from_samples

if TYPE_CHECKING:
    from lib.type_aliases import Real


def reflect(point: tuple[Real, Real], axis: Matrix) -> tuple[Expr, Expr]:
    foot_x, foot_y = point_to_xy(perpendicular_foot(point, axis))
    return (2 * foot_x - point[0], 2 * foot_y - point[1])


axis = Matrix(symbols("a:c"))
samples = [(1, 0), (0, 1), (-1, 0), (0, -1)]
transform = homography_from_samples(samples, [reflect(s, axis) for s in samples])

print("\nTransformation matrix that reflects to the ax+by+c=0 line:\n")
pprint(transform.applyfunc(factor))
print()
