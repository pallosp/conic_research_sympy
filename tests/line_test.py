import pytest
from sympy import I, Matrix, MatrixBase, MatrixSymbol, Rational, symbols
from sympy.abc import x, y

from lib.incidence import line_contains_point
from lib.line import (
    IDEAL_LINE,
    X_AXIS,
    Y_AXIS,
    ZERO_LINE,
    angle_bisector,
    are_parallel,
    are_perpendicular,
    horizontal_line,
    is_isotropic_line,
    line_between,
    line_normal,
    line_through_point,
    offset_line,
    parallel_line,
    perpendicular_bisector,
    perpendicular_line,
    vertical_line,
)
from lib.matrix import is_nonzero_multiple
from lib.point import (
    CIRCULAR_POINTS,
    ORIGIN,
    ZERO_POINT,
    centroid,
    ideal_point,
    ideal_point_on_line,
)


class TestOffsetLine:
    def test_axis_parallel(self):
        assert offset_line(horizontal_line(1), 2) == horizontal_line(3)
        assert offset_line(horizontal_line(1) * 5, 2) == horizontal_line(3) * 5
        assert offset_line(vertical_line(1), 2) == vertical_line(-1)

    def test_negative_distance(self):
        assert offset_line(horizontal_line(1), -2) == horizontal_line(-1)

    def test_diagonal(self):
        # (-3/5, -4/5) is on the line; the unit normal is (3/5, 4/5).
        shifted = offset_line(Matrix([3, 4, 5]), 10)
        assert line_contains_point(shifted, (6 - Rational(3, 5), 8 - Rational(4, 5)))

    def test_ideal_line(self):
        assert offset_line(IDEAL_LINE, 2) == IDEAL_LINE


class TestPerpendicularLine:
    def test_numeric(self):
        assert perpendicular_line(X_AXIS, (0, 1)) == Y_AXIS

    def test_symbolic(self):
        to_line = Matrix(symbols("a b c"))
        point = symbols("x y")
        line = perpendicular_line(to_line, point)
        assert line_contains_point(line, point)
        assert are_perpendicular(line, to_line)

    def test_complex(self):
        to_line = Matrix([1, I, 2])
        point = (I, 3)
        line = perpendicular_line(to_line, point)
        assert line_contains_point(line, point)
        assert are_perpendicular(line, to_line)


class TestLineThroughPoint:
    def test_missing_direction_and_normal(self):
        point = symbols("x y")
        with pytest.raises(ValueError, match="Specify exactly one"):
            line_through_point(point)

    def test_overspecified_direction_and_normal(self):
        point = symbols("x y")
        direction = symbols("dx dy")
        normal = symbols("nx ny")
        with pytest.raises(ValueError, match="Specify exactly one"):
            line_through_point(point, direction=direction, normal=normal)

    def test_direction_specified(self):
        point = symbols("x y")
        direction = symbols("dx dy")
        line = line_through_point(point, direction=direction)
        assert line_contains_point(line, point)
        assert ideal_point_on_line(line) == Matrix((*direction, 0))

    def test_normal_vector_specified(self):
        point = symbols("x y")
        normal = symbols("nx ny")
        line = line_through_point(point, normal=normal)
        assert line_contains_point(line, point)
        assert line_normal(line) == ideal_point(*normal)

    def test_zero_direction_or_normal(self):
        point = symbols("x y")
        assert line_through_point(point, direction=(0, 0)) == ZERO_LINE
        assert line_through_point(point, normal=(0, 0)) == ZERO_LINE

    def test_invalid_direction_or_normal_vector(self):
        point = symbols("x y")
        with pytest.raises(ValueError, match="2D vector or an ideal point"):
            line_through_point(point, direction=(1, 2, 1))
        with pytest.raises(ValueError, match="2D vector or an ideal point"):
            line_through_point(point, normal=(1, 2, 1))


class TestAngleBisector:
    def test_bisector_of_axes(self):
        assert X_AXIS.dot(Matrix([1, 1, 1])) > 0
        assert Y_AXIS.dot(Matrix([1, 1, 1])) < 0

        bisector = angle_bisector(X_AXIS, Y_AXIS)
        assert line_contains_point(bisector, ORIGIN)
        assert line_contains_point(bisector, (1, -1))

        bisector = angle_bisector(X_AXIS, -Y_AXIS)
        assert line_contains_point(bisector, ORIGIN)
        assert line_contains_point(bisector, (1, 1))

    def test_parallel_lines_same_direction(self):
        line1 = horizontal_line(1)
        line2 = horizontal_line(3)
        center_line = angle_bisector(line1, line2)
        assert is_nonzero_multiple(center_line, IDEAL_LINE)

    def test_parallel_lines_opposite_direction(self):
        line1 = horizontal_line(1)
        line2 = -horizontal_line(3)
        center_line = angle_bisector(line1, line2)
        assert is_nonzero_multiple(center_line, horizontal_line(2))

    def test_coincident_lines_same_direction(self):
        line = Matrix([1, 2, 3])
        assert angle_bisector(line, line * 2).is_zero_matrix

    def test_coincident_lines_opposite_direction(self):
        line = Matrix([1, 2, 3])
        assert is_nonzero_multiple(angle_bisector(line, -line), line)

    def test_two_ideal_lines(self):
        assert angle_bisector(IDEAL_LINE, IDEAL_LINE).is_zero_matrix
        assert angle_bisector(IDEAL_LINE, -IDEAL_LINE).is_zero_matrix

    def test_real_and_ideal_lines(self):
        real_line = Matrix([1, 2, 3])
        assert is_nonzero_multiple(angle_bisector(real_line, IDEAL_LINE), IDEAL_LINE)


class TestPerpendicularBisector:
    def test_symbolic(self):
        point1 = symbols("x1 y1")
        point2 = symbols("x2 y2")
        bisector = perpendicular_bisector(point1, point2)
        center = centroid(point1, point2)
        assert line_contains_point(bisector, center)
        assert are_perpendicular(bisector, line_between(point1, point2))

    def test_complex(self):
        point1, point2 = (I, 0), (1, 2 * I)
        bisector = perpendicular_bisector(point1, point2)
        assert line_contains_point(bisector, centroid(point1, point2))
        assert are_perpendicular(bisector, line_between(point1, point2))

    def test_isotropic_offset(self):
        # (1, i) is an isotropic vector: perpendicular to itself.
        point1, point2 = (0, 0), (1, I)
        bisector = perpendicular_bisector(point1, point2)
        assert is_nonzero_multiple(bisector, line_between(point1, point2))


class TestLineNormal:
    def test_numeric(self):
        line = Matrix([1, 2, 3])
        assert line_normal(line) == ideal_point(1, 2)
        assert line_normal(line, toward=(5, 5)) == ideal_point(1, 2)
        assert line_normal(line, toward=(-5, -5)) == ideal_point(-1, -2)
        assert line_normal(line, toward=(-1, -1)) == ZERO_POINT
        assert line_normal(line, toward=(-5, -5, -1)) == ideal_point(-1, -2)
        assert line_normal(line, toward=(-1, 0)) == ideal_point(1, 2)
        assert line_normal(line, toward=(-1, 0, 0)) == ideal_point(-1, -2)

    def test_matrix_expression(self):
        line = MatrixSymbol("l", 3, 1)
        assert line_normal(line) == ideal_point(*line[:2])


class TestAreParallel:
    def test_numeric(self):
        assert are_parallel(horizontal_line(1), horizontal_line(2))
        assert are_parallel(horizontal_line(1), Y_AXIS) is False
        assert are_parallel(Y_AXIS, IDEAL_LINE)
        assert are_parallel(Y_AXIS, parallel_line(Y_AXIS, (1, 1)))

    def test_symbolic(self):
        assert are_parallel(Matrix([x, x * 2, 0]), Matrix([x * 2, x * 4, 0]))
        assert are_parallel(Matrix([x, x + x, 0]), Matrix([x, x + 1, 0])) is None

    def test_complex(self):
        line = Matrix([1, I, 2])
        assert are_parallel(line, parallel_line(line, (I, 3)))
        assert are_parallel(line, Matrix([I, 1, 2])) is False


class TestArePerpendicular:
    def test_numeric(self):
        assert are_perpendicular(horizontal_line(1), Y_AXIS)
        assert are_perpendicular(horizontal_line(1), horizontal_line(2)) is False
        assert are_perpendicular(horizontal_line(1), IDEAL_LINE)

    def test_symbolic(self):
        assert are_perpendicular(horizontal_line(y), vertical_line(x))


class TestIsIsotropicLine:
    @pytest.mark.parametrize("circular_point", CIRCULAR_POINTS)
    def test_lines_through_circular_points(self, circular_point: MatrixBase) -> None:
        assert is_isotropic_line(line_between((x, y), circular_point))

    def test_self_perpendicular(self):
        line = Matrix([1, I, 2])
        assert is_isotropic_line(line)
        assert are_perpendicular(line, line)

    def test_real_line(self):
        assert is_isotropic_line(X_AXIS) is False

    def test_ideal_line(self):
        assert is_isotropic_line(IDEAL_LINE) is False

    def test_symbolic(self):
        a = symbols("a")
        assert is_isotropic_line(Matrix([a, a * I, 1])) is None
