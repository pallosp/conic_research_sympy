import pytest
from sympy import Expr, I, Matrix, Symbol, factor, nan, pi, simplify, symbols

from lib.central_conic import conic_center, primary_radius, secondary_radius
from lib.circle import UNIT_CIRCLE, circle
from lib.conic_classes import is_ellipse
from lib.degenerate_conic import double_line_conic
from lib.ellipse import (
    ellipse,
    ellipse_from_foci_and_point,
)
from lib.incidence import conic_contains_point
from lib.line import line_between
from lib.matrix import is_nonzero_multiple
from lib.point import ORIGIN


class TestEllipseFromParams:
    def test_unit_circle_ellipse(self):
        assert ellipse(ORIGIN, 1, 1) == UNIT_CIRCLE

    def test_overspecified(self):
        with pytest.raises(ValueError, match="not both"):
            ellipse(ORIGIN, 1, 1, r1_angle=0, r1_direction=(1, 0))

    def test_wrong_r1_direction(self):
        with pytest.raises(ValueError, match="must be a 2D vector or an ideal point"):
            ellipse(ORIGIN, 1, 1, r1_direction=(1, 1, 1))

    def test_center(self):
        center = Matrix(symbols("x y"))
        r1, r2 = symbols("r1 r2")
        r1_direction = symbols("r1_x r1_y")
        symbolic_ellipse = ellipse(center, r1, r2, r1_direction=r1_direction)
        assert center == conic_center(symbolic_ellipse).applyfunc(factor)

    def test_axis_direction_vector_length_invariance(self):
        center = symbols("x y")
        r1, r2, r1_dir_x, r1_dir_y = symbols("r1 r2 dx dy", positive=True)
        conic1 = ellipse(center, r1, r2, r1_direction=(r1_dir_x, r1_dir_y))
        conic2 = ellipse(center, r1, r2, r1_direction=(r1_dir_x * -2, r1_dir_y * -2))
        assert is_nonzero_multiple(conic1, conic2)

    def test_radii_circle(self):
        center = symbols("x y")
        r = Symbol("r", nonnegative=True)
        circle = ellipse(center, r, r)
        assert primary_radius(circle) == r
        assert secondary_radius(circle) == r

    def test_radii_numeric(self):
        conic = ellipse((1, 2), 3, 4, r1_direction=(5, 6))
        assert primary_radius(conic) == 4
        assert secondary_radius(conic) == 3

        conic = ellipse((1, 2), 3, 4, r1_angle=pi / 6)
        assert primary_radius(conic) == 4
        assert secondary_radius(conic) == 3

    def test_radii_general_case(self):
        center = symbols("x y")
        r_min, r_diff = symbols("r_min r_diff", positive=True)
        r_max = r_min + r_diff
        symbolic_ellipse = ellipse(center, r_min, r_max, r1_direction=(73, -25))
        assert factor(simplify(primary_radius(symbolic_ellipse))) == r_max
        assert factor(simplify(secondary_radius(symbolic_ellipse))) == r_min


class TestEllipseFromFociAndPoint:
    def test_numeric_ellipse(self):
        f1 = (1, 2)
        f2 = (3, 4)
        p = (0, 0)
        ellipse = ellipse_from_foci_and_point(f1, f2, p)
        assert is_ellipse(ellipse)
        center = [coord.simplify() for coord in conic_center(ellipse).flat()]
        assert center == [2, 3]
        assert conic_contains_point(ellipse, p)

    @pytest.mark.parametrize("scale", [-1, I])
    def test_independent_of_point_scaling(self, scale: Expr):
        f1, f2, p = Matrix([1, 2, 1]), Matrix([3, 4, 1]), Matrix([0, 0, 1])
        expected = ellipse_from_foci_and_point(f1, f2, p)
        assert ellipse_from_foci_and_point(f1 * scale, f2, p) == expected
        assert ellipse_from_foci_and_point(f1, f2 * scale, p) == expected
        assert ellipse_from_foci_and_point(f1, f2, p * scale) == expected

    def test_collinear_points(self):
        f1 = (1, 2)
        f2 = (3, 4)
        conic = ellipse_from_foci_and_point(f1, f2, (2, 3))
        assert is_nonzero_multiple(conic, double_line_conic(line_between(f1, f2)))
        conic = ellipse_from_foci_and_point(f1, f2, (1, 2))
        assert is_nonzero_multiple(conic, double_line_conic(line_between(f1, f2)))

    def test_collinear_point_outside_foci(self):
        f1 = (1, 2)
        f2 = (3, 4)
        conic = ellipse_from_foci_and_point(f1, f2, (4, 5))
        assert is_ellipse(conic)

    def test_coincident_foci(self):
        f = (2, 3)
        p = (5, 7)
        circular_ellipse = ellipse_from_foci_and_point(f, f, p)
        assert is_nonzero_multiple(circular_ellipse, circle(f, r=5))

    def test_coincident_foci_and_point(self):
        assert ellipse_from_foci_and_point((1, 2), (1, 2), (1, 2)).is_zero_matrix

    def test_ideal_point_focus(self):
        f1 = (1, 2)
        f2 = (3, 4, 0)
        p = (5, 6)
        assert nan in ellipse_from_foci_and_point(f1, f2, p).flat()

    def test_ideal_incident_point(self):
        f1 = (1, 2)
        f2 = (3, 4)
        p = (5, 6, 0)
        assert nan in ellipse_from_foci_and_point(f1, f2, p).flat()
