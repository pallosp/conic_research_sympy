import itertools
from typing import TYPE_CHECKING

import pytest
from sympy import (
    I,
    Matrix,
    MatrixSymbol,
    Symbol,
    cos,
    simplify,
    sin,
    sqrt,
    symbols,
    trigsimp,
)
from sympy.abc import x, y

from lib.circle import IMAGINARY_UNIT_CIRCLE, UNIT_CIRCLE, circle
from lib.conic import conic_from_focus_and_directrix, conic_from_poly
from lib.degenerate_conic import (
    DOUBLE_IDEAL_LINE,
    double_line_conic,
    line_pair_conic,
    point_conic,
)
from lib.ellipse import ellipse
from lib.incidence import (
    are_cocircular,
    are_collinear,
    are_concurrent,
    are_on_same_conic,
    conic_contains_line,
    conic_contains_point,
    is_inside,
    is_inside_polar_conic,
    is_outside,
    is_outside_polar_conic,
    is_tangent,
    line_contains_point,
    polar_conic_contains_point,
)
from lib.line import (
    IDEAL_LINE,
    X_AXIS,
    Y_AXIS,
    horizontal_line,
    line_through_point,
    vertical_line,
)
from lib.point import CIRCULAR_POINTS, ORIGIN
from lib.polar_conic import (
    POLAR_UNIT_CIRCLE,
    conic_from_polar_matrix,
    hyperbola_to_polar_matrix,
)
from lib.transform import scale, transform_polar_conic, translate
from lib.type_aliases import Conic
from tests.sample_conics import (
    CIRCLE,
    DOUBLE_FINITE_LINE,
    sample_conics,
)

if TYPE_CHECKING:
    from lib.type_aliases import Point


class TestConicContainsPoint:
    def test_numeric(self):
        conic = conic_from_poly(x * y - 6)
        assert conic_contains_point(conic, (3, 2)) is True
        assert conic_contains_point(conic, (1, 0, 0)) is True
        assert conic_contains_point(conic, (1, 1, 0)) is False

    def test_symbolic(self):
        x, y = symbols("x y", real=True)
        conic = conic_from_poly(x * y - 6, x=x, y=y)
        assert conic_contains_point(conic, (x, y)) is None
        assert conic_contains_point(conic, (x, 0, 0)) is True
        assert conic_contains_point(conic, (x, -x)) is False

    def test_matrix_expr(self):
        conic = conic_from_poly(x * y - 6)
        assert conic_contains_point(conic, MatrixSymbol("p", 3, 1)) is None
        assert conic_contains_point(conic, MatrixSymbol("q", 2, 1)) is None
        assert conic_contains_point(MatrixSymbol("C", 3, 3), (0, 0, 0)) is True


class TestPolarConicContainsPoint:
    def test_circle(self):
        circle = transform_polar_conic(POLAR_UNIT_CIRCLE, translate((1, 2)) * scale(3))
        assert polar_conic_contains_point(circle, (1, -1)) is True
        assert polar_conic_contains_point(circle, (4, 2, 1)) is True
        assert polar_conic_contains_point(circle, (-4, -2, -1)) is True
        assert polar_conic_contains_point(circle, (0, 0)) is False

        x, y = symbols("x y", positive=True)
        assert polar_conic_contains_point(circle, (x, y, 0)) is False
        assert polar_conic_contains_point(circle, (x, y, 1)) is None


class TestIsInsideIsOutsidePolarConic:
    def test_circle(self):
        circle = transform_polar_conic(POLAR_UNIT_CIRCLE, translate((1, 2)) * scale(3))
        assert is_inside_polar_conic(circle, (1, 2)) is True
        assert is_outside_polar_conic(circle, (1, 2)) is False

        assert is_inside_polar_conic(circle, (10, 0)) is False
        assert is_outside_polar_conic(circle, (10, 0)) is True

    def test_point_on_conic(self):
        assert is_inside_polar_conic(POLAR_UNIT_CIRCLE, (1, 0)) is False
        assert is_outside_polar_conic(POLAR_UNIT_CIRCLE, (1, 0)) is False

    def test_hyperbola(self):
        hyperbola = hyperbola_to_polar_matrix(conic_from_poly(x * x - y * y - 1))
        # Within a branch
        assert is_inside_polar_conic(hyperbola, (3, 0)) is True
        # Between the branches
        assert is_outside_polar_conic(hyperbola, (0, 0)) is True

    def test_ideal_point(self):
        assert is_outside_polar_conic(POLAR_UNIT_CIRCLE, (1, 0, 0)) is True

    def test_scale_invariance(self):
        assert is_inside_polar_conic(-2 * POLAR_UNIT_CIRCLE, (0, 0, -3)) is True
        assert is_outside_polar_conic(-2 * POLAR_UNIT_CIRCLE, (-4, 0, -2)) is True

    def test_singular_matrix(self):
        # Without the det(P) ≠ 0 check, the origin would count as inside.
        polar_conic = Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 0]])
        assert is_inside_polar_conic(polar_conic, (0, 0)) is False
        assert is_outside_polar_conic(polar_conic, (0, 0)) is False

    def test_agrees_with_quadratic_form(self):
        polar_conic = Matrix([[1, 2, -1], [0, 3, 2], [1, -1, 4]])
        conic = conic_from_polar_matrix(polar_conic)

        # Images of points inside the unit circle
        inside_points: list[Point] = [(-1, 2, 4), (-1, 4, 9)]
        for point in inside_points:
            assert is_inside_polar_conic(polar_conic, point) is True
            assert is_inside(conic, point) is True

        outside_points: list[Point] = [(0, 0), (5, -5), (1, 1, 0), (2, -1, 0)]
        for point in outside_points:
            assert is_outside_polar_conic(polar_conic, point) is True
            assert is_outside(conic, point) is True

    def test_determinant_needs_simplification(self):
        # det = sin²t + cos²t, which is non-zero only after simplification
        t = Symbol("t", real=True)
        rotation = Matrix([[cos(t), -sin(t), 0], [sin(t), cos(t), 0], [0, 0, 1]])
        assert is_inside_polar_conic(rotation, (0, 0)) is None
        assert is_inside_polar_conic(rotation, (0, 0), simplifier=simplify) is True
        assert is_outside_polar_conic(rotation, (2, 0), simplifier=simplify) is True

    def test_symbolic(self):
        center = symbols("cx cy", real=True)
        r = Symbol("r", positive=True)
        circle = transform_polar_conic(POLAR_UNIT_CIRCLE, translate(center) * scale(r))
        assert is_inside_polar_conic(circle, center) is True

        px, py = symbols("px py", real=True)
        assert is_inside_polar_conic(circle, (px, py)) is None
        assert is_outside_polar_conic(circle, (px, py)) is None


class TestConicContainsLine:
    def test_circle_symbolic(self):
        line = Matrix(symbols("a:c", positive=True))
        assert conic_contains_line(CIRCLE, line) is False

    def test_parabola_symbolic(self):
        focus = (0, 0)
        directrix = Matrix(symbols("d:3", positive=True))
        conic = conic_from_focus_and_directrix(focus, directrix, 1)
        line = Matrix(symbols("a:c", positive=True))
        assert conic_contains_line(conic, line) is False

    def test_line_pair_symbolic(self):
        line1 = Matrix(symbols("a:c"))
        line2 = X_AXIS
        conic = line_pair_conic(line1, line2)
        assert conic_contains_line(conic, line1) is True
        assert conic_contains_line(conic, line2) is True
        assert conic_contains_line(conic, Y_AXIS) is None
        assert conic_contains_line(conic, IDEAL_LINE) is None

    def test_coincident_line_pair_numeric(self):
        conic = line_pair_conic(X_AXIS, X_AXIS)
        assert conic_contains_line(conic, X_AXIS) is True
        assert conic_contains_line(conic, Y_AXIS) is False
        assert conic_contains_line(conic, horizontal_line(1)) is False

    def test_point_conic_numeric(self):
        conic = circle((0, 0), r=0)
        assert conic_contains_line(conic, X_AXIS) is False
        assert conic_contains_line(conic, horizontal_line(1)) is False
        assert conic_contains_line(conic, Matrix([1, I, 0])) is True


class TestIsTangent:
    def test_circle(self):
        conic = circle((1, 2), r=3)
        assert is_tangent(conic, horizontal_line(5)) is True
        assert is_tangent(conic, horizontal_line(2)) is False
        assert is_tangent(conic, horizontal_line(6)) is False
        assert is_tangent(conic, horizontal_line(-1)) is True

    @pytest.mark.parametrize("conic", sample_conics(central=True))
    def test_ideal_line_central_conic(self, conic: Conic):
        assert is_tangent(conic, IDEAL_LINE) is False

    @pytest.mark.parametrize("conic", sample_conics(central=False))
    def test_ideal_line_non_central_conic(self, conic: Conic):
        assert is_tangent(conic, IDEAL_LINE) is True

    def test_hyperbola_asymptote(self):
        assert is_tangent(conic_from_poly(x * y - 6), X_AXIS) is True

    def test_crossing_line_pair(self):
        conic = line_pair_conic(X_AXIS, Y_AXIS)
        assert is_tangent(conic, X_AXIS) is True
        assert is_tangent(conic, Matrix([1, 1, 0])) is True
        assert is_tangent(conic, horizontal_line(1)) is False

    def test_parallel_line_pair(self):
        conic = line_pair_conic(horizontal_line(1), horizontal_line(-1))
        assert is_tangent(conic, horizontal_line(3)) is True
        assert is_tangent(conic, Y_AXIS) is False

    def test_double_line(self):
        assert is_tangent(DOUBLE_FINITE_LINE, Y_AXIS) is True
        assert is_tangent(DOUBLE_FINITE_LINE, Matrix([1, 2, 3])) is True

    def test_symbolic(self):
        r = Symbol("r", positive=True)
        conic = circle((0, 0), r=r)
        assert is_tangent(conic, horizontal_line(r)) is True
        assert is_tangent(conic, horizontal_line(2 * r)) is False
        assert is_tangent(conic, Matrix(symbols("a:c"))) is None

    def test_matrix_expr(self):
        assert is_tangent(CIRCLE, MatrixSymbol("l", 3, 1)) is None


class TestIsInsideIsOutside:
    def test_circle(self):
        # center
        assert is_inside(UNIT_CIRCLE, (0, 0)) is True
        assert is_outside(UNIT_CIRCLE, (0, 0)) is False

        # outside point
        assert is_inside(UNIT_CIRCLE, (2, 0)) is False
        assert is_outside(UNIT_CIRCLE, (2, 0)) is True

        # perimeter point
        assert is_inside(UNIT_CIRCLE, (1, 0)) is False
        assert is_outside(UNIT_CIRCLE, (1, 0)) is False

    def test_hyperbola(self):
        hyperbola = conic_from_poly(x * y - 1)

        # Within a branch
        assert is_inside(hyperbola, (3, 2)) is True
        assert is_inside(hyperbola, (-3, -2)) is True

        # Between the branches
        assert is_outside(hyperbola, (0, 0)) is True
        assert is_outside(hyperbola, (1, -1)) is True

        # No tangent has direction (1, 1)
        assert is_inside(hyperbola, (1, 1, 0)) is True

        # Two tangents have direction (1, -1)
        assert is_outside(hyperbola, (1, -1, 0)) is True

    def test_imaginary_ellipse(self):
        assert is_inside(IMAGINARY_UNIT_CIRCLE, (0, 0)) is True
        assert is_inside(IMAGINARY_UNIT_CIRCLE, (5, 7)) is True

    def test_crossing_lines(self):
        # Positive regions of the normalized conic are inside.
        crossing = conic_from_poly(x * y)
        assert is_inside(crossing, (3, 2)) is True
        assert is_outside(crossing, (3, -2)) is True

    def test_parallel_lines(self):
        parallel = line_pair_conic(horizontal_line(1), horizontal_line(-1))
        assert is_inside(parallel, (5, 0)) is True
        assert is_inside(-2 * parallel, (5, 0)) is True
        assert is_outside(parallel, (0, 3)) is True

    def test_point_conic(self):
        conic = point_conic((1, 2))
        assert is_outside(conic, (2, 3)) is True
        assert is_inside(conic, (1, 2)) is False
        assert is_outside(conic, (1, 2)) is False

    def test_double_line(self):
        conic = double_line_conic(X_AXIS)
        assert is_outside(conic, (3, 2)) is True
        assert is_inside(conic, (3, 0)) is False
        assert is_outside(conic, (3, 0)) is False

    def test_symbolic_circle(self):
        center = symbols("x y")
        r = Symbol("r", positive=True)
        assert is_inside(circle(center, r=r), center) is True

    def test_symbolic_point_conic(self):
        conic = point_conic(symbols("cx cy cz", real=True))
        point = symbols("px py pz", real=True)
        # sympy doesn't recognize that the conic equation can be rewritten as a
        # sum of squares (feature request: github.com/sympy/sympy/issues/11332)
        assert is_inside(conic, point) is None

    def test_symbolic_ellipse(self):
        center = symbols("cx cy", real=True)
        r1, r2 = symbols("r1 r2", positive=True)
        conic = ellipse(center, r1, r2, r1_angle=Symbol("theta", real=True))
        # Needs sin²θ + cos²θ = 1
        assert is_inside(conic, center) is None
        assert is_inside(conic, center, simplifier=trigsimp) is True

    def test_symbolic_parabola(self):
        a = Symbol("a", positive=True)
        b = Symbol("b", real=True)
        c = Symbol("c", real=True, nonzero=True)
        parabola = conic_from_focus_and_directrix(ORIGIN, Matrix([a, b, c]), 1)
        assert is_inside(parabola, ORIGIN) is True

    def test_symbolic_double_ideal_line(self):
        x, y = symbols("x y")
        assert is_outside(DOUBLE_IDEAL_LINE, (x, y)) is True
        assert is_outside(DOUBLE_IDEAL_LINE, (x, y, 0)) is False


class TestLineContainsPoint:
    def test_numeric(self):
        line = Matrix([1, 1, -3])  # x+y=3
        assert line_contains_point(line, (2, 1)) is True
        assert line_contains_point(line, (2, 2)) is False

    def test_symbolic(self):
        line = Matrix([1, 1, -3])  # x+y=3
        x = Symbol("x")
        assert line_contains_point(line, (x, 3 - x)) is True
        assert line_contains_point(line, (x, 2 - x)) is False
        assert line_contains_point(line, (x, 1)) is None

    def test_matrix_expr(self):
        line = MatrixSymbol("l", 3, 1)
        assert line_contains_point(line, (1, 2)) is None
        assert line_contains_point(line, (line[1, 0], -line[0, 0], 0)) is True
        assert line_contains_point(Matrix([1, 1, -3]), MatrixSymbol("p", 3, 1)) is None


class TestAreCollinear:
    def test_less_than_three_points(self):
        assert are_collinear([(1, 2)]) is True
        assert are_collinear([(1, 2), (3, 4)]) is True
        assert are_collinear([(1, 2), (3, 4, 0)]) is True

    def test_three_points_numeric(self):
        assert are_collinear([(1, 2), (3, 4), (5, 6)]) is True
        assert are_collinear([(1, 2), (3, 4), (5, 7)]) is False
        assert are_collinear([(1, 2), (3, 4), (1, 1, 0)]) is True
        assert are_collinear([(1, 2), (3, 4), (1, 2, 0)]) is False

    def test_three_points_symbolic(self):
        x = Symbol("x")
        assert are_collinear([(1, 2), (3, 4), (x, x + 1)]) is True
        assert are_collinear([(1, 2), (3, 4), (x, x)]) is False
        assert are_collinear([(1, 2), (3, 4), symbols("x y")]) is None

    def test_four_points_numeric(self):
        assert are_collinear([(1, 2), (1, 2), (3, 4), (5, 6)]) is True
        assert are_collinear([(1, 2), (1, 2), (3, 4), (5, 7)]) is False
        assert are_collinear([(1, 2), (3, 4), (5, 6), (7, 8)]) is True
        assert are_collinear([(1, 2), (3, 4), (5, 6), (7, 9)]) is False

    def test_three_complex_points(self):
        assert are_collinear([(0, 0), (1, 0), (0, I)]) is False

    def test_four_complex_points(self):
        # M·Mᵀ singular, although the points are not collinear
        assert are_collinear([(1, 1), (-1, 1), (I, 0), (-I, 0)]) is False


class TestAreConcurrent:
    def test_symbolic_lines(self):
        p = symbols("x y")
        line1 = line_through_point(p, direction=symbols("x1 y1"))
        line2 = line_through_point(p, direction=symbols("x2 y2"))
        line3 = line_through_point(p, direction=symbols("x3 y3"))
        line4 = line_through_point(p, direction=symbols("x4 y4"))
        assert are_concurrent([line1, line2, line3]) is True
        assert are_concurrent([line1, line2, line3, line4]) is True
        assert are_concurrent([line1, line2, X_AXIS]) is None

    def test_symbolic_triangle(self):
        line = Matrix(symbols("a:c", positive=True))
        assert are_concurrent([X_AXIS, Y_AXIS, line]) is False

    def test_symbolic_parallels(self):
        horiz1 = horizontal_line(Symbol("y1", positive=True))
        horiz2 = horizontal_line(Symbol("y2", negative=True))
        horiz3 = horizontal_line(Symbol("y3"))
        assert are_concurrent([X_AXIS, horiz1, horiz2]) is True
        assert are_concurrent([X_AXIS, horiz1, horiz2, horiz3]) is True
        assert are_concurrent([horiz1, horiz2, Y_AXIS]) is False
        assert are_concurrent([horiz1, horiz2, X_AXIS, Y_AXIS]) is False
        # This is actually False, but Sympy 1.14 can't prove it.
        assert are_concurrent([horiz1, horiz2, horiz3, Y_AXIS]) is None

    def test_four_complex_lines(self):
        parallels = [vertical_line(-1), vertical_line(1)]
        complex_lines = [Matrix([I, 1, 1]), Matrix([-I, 1, 1])]
        assert are_concurrent([*parallels, *complex_lines]) is False


class TestAreOnSameConic:
    def test_five_points(self):
        points = [(0, 1), (1, 2), (3, 5), (8, 13), (21, 34)]
        assert are_on_same_conic(points) is True

    def test_parabola(self):
        points = [(x, x * x) for x in range(6)]
        assert are_on_same_conic(points) is True
        assert are_on_same_conic([*points[:5], (0, 1, 0)]) is True
        assert are_on_same_conic([*points[:5], (0, -1, 0)]) is True
        assert are_on_same_conic([*points[:5], (1, 0, 0)]) is False

    def test_symbolic_line_pair(self):
        x0, x1, x2, y0, y1, y2 = symbols("x:3 y:3")
        points = [(x0, 0), (x1, 0), (x2, 0), (0, y0), (0, y1), (0, y2)]
        assert are_on_same_conic(points) is True

    def test_custom_simplifier(self):
        x = Symbol("x")
        points: list[Point] = [
            (0, 1),
            (1, 0),
            (-1, 0),
            (0, -1),
            (sin(x), cos(x)),
            (sin(y), cos(y)),
        ]
        assert are_on_same_conic(points) is None
        assert are_on_same_conic(points, simplifier=trigsimp) is True


class TestAreCocircular:
    def test_three_points(self):
        x1, y1, x2, y2, x3, y3 = symbols("x1 y1 x2 y2 x3 y3")
        assert are_cocircular([(x1, y1), (x2, y2), (x3, y3)]) is True

    def test_four_points_two_coincident(self):
        x1, y1, x2, y2, x3, y3 = symbols("x1 y1 x2 y2 x3 y3")
        assert are_cocircular([(x1, y1), (x2, y2), (x3, y3), (x1, y1)]) is True

    def test_four_different_points(self):
        assert are_cocircular([(1, 0), (0, 1), (-1, 0), (0, -1)]) is True
        assert are_cocircular([(1, 0), (0, 1), (-1, 0), (0, -2)]) is False
        x = Symbol("x")
        assert are_cocircular([(1, 0), (0, 1), (-1, 0), (0, x)]) is None

    def test_three_symbolic_two_circular_points(self):
        p1, p2, p3 = symbols("x1 y1"), symbols("x2 y2"), symbols("x3 y3")
        assert are_cocircular([p1, p2, p3, *CIRCULAR_POINTS]) is True

    def test_complex_point_off_the_circle(self):
        square_corners = [(0, 0), (1, 0), (0, 1), (1, 1)]
        assert are_cocircular([*square_corners[:3], (1, I)]) is False
        assert are_cocircular([*square_corners, (1, I)]) is False

    def test_five_cocircular_points(self):
        cocircular_points = [(2, 0), (0, 2), (-2, 0), (0, -2), (sqrt(2), sqrt(2))]
        assert are_cocircular(cocircular_points) is True

    def test_four_collinear_points(self):
        assert are_cocircular([(0, 0), (1, 0), (2, 0), (3, 0)]) is True

    def test_collinear_points_plus_an_ideal_point(self):
        ideal_point = [*symbols("x y", nonzero=True), 0]
        assert are_cocircular([(0, 0), (1, 0), (2, 0), ideal_point]) is True

    def test_triangle_plus_an_ideal_point(self):
        ideal_point = [*symbols("x y", nonzero=True), 0]
        assert are_cocircular([(1, 0), (0, 0), (0, 1), ideal_point]) is False

    def test_parallel_lines(self):
        parallel_lines = list(itertools.product([0, 1, 2], [0, 1]))
        assert are_cocircular(parallel_lines) is False
