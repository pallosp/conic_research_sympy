from typing import TYPE_CHECKING

import pytest
from sympy import (
    Expr,
    I,
    Matrix,
    MatrixSymbol,
    Poly,
    Rational,
    S,
    Symbol,
    cos,
    exp,
    expand,
    factor,
    log,
    nan,
    oo,
    sin,
    sqrt,
    symbols,
    trigsimp,
    zoo,
)
from sympy.abc import x, y

from lib.central_conic import (
    center_directrix_distance,
    central_conic_covertices,
    central_conic_directrices,
    central_conic_foci,
    central_conic_vertices,
    conic_center,
    conic_from_center_and_points,
    conic_from_foci_and_radius,
    linear_eccentricity,
    primary_radius,
    secondary_radius,
    shrink_conic_to_zero,
)
from lib.circle import IMAGINARY_UNIT_CIRCLE, UNIT_CIRCLE, circle
from lib.conic import (
    conic_from_focus_and_directrix,
    conic_from_poly,
    conic_through_points,
    conics_from_points_and_tangent,
    conjugate_axis,
    directrices,
    directrix_pair_conic,
    eccentricity,
    focal_axis,
    focal_length,
    focal_parameter,
    ideal_points,
    latus_rectum,
    polar_line,
    pole_point,
    projective_conic_center,
    tangent_pair_conic,
    tangents_through_point,
)
from lib.conic_classes import (
    is_ellipse,
    is_finite_point_conic,
    is_hyperbola,
    is_imaginary_ellipse,
    is_nondegenerate,
    is_parabola,
    is_point_conic,
    is_rectangular_hyperbola,
)
from lib.conic_direction import (
    conjugate_eigenvalue,
    focal_axis_direction,
    focal_eigenvalue,
)
from lib.degenerate_conic import (
    DOUBLE_IDEAL_LINE,
    ZERO_CONIC,
    double_line_conic,
    extract_point,
    line_pair_conic,
    point_conic,
    split_to_lines,
)
from lib.distance import point_line_distance
from lib.ellipse import ellipse
from lib.incidence import conic_contains_point, is_tangent, line_contains_point
from lib.intersection import conic_x_line, line_x_line
from lib.line import (
    IDEAL_LINE,
    X_AXIS,
    Y_AXIS,
    ZERO_LINE,
    angle_bisector,
    horizontal_line,
    line_between,
    line_through_point,
    perpendicular_line,
    vertical_line,
)
from lib.matrix import (
    conic_matrix,
    is_nonzero_multiple,
    is_positive_multiple,
    is_real_matrix,
    quadratic_form,
)
from lib.parabola import parabola_directrix
from lib.point import (
    CIRCULAR_POINTS,
    ORIGIN,
    ZERO_POINT,
    direction_to_xy,
    ideal_point,
    ideal_point_on_line,
)
from tests.sample_conics import (
    CIRCLE,
    CROSSING_LINES,
    DOUBLE_FINITE_LINE,
    ELLIPSE,
    FINITE_POINT_CONIC,
    HYPERBOLA,
    IDEAL_POINT_CONIC,
    IMAGINARY_CIRCLE,
    IMAGINARY_ELLIPSE,
    LINE_AND_IDEAL_LINE,
    PARABOLA,
    PARALLEL_LINES,
    ZERO_RADIUS_CIRCLE,
    sample_conics,
)
from tests.utils import are_projective_sets_equal, is_explicit_matrix

if TYPE_CHECKING:
    from lib.type_aliases import Conic, Line, Point, Real


class TestConicFromPoly:
    def test_expr(self):
        poly = (x + 2) * (3 * y - 4) + x**2
        point = Matrix([x, y, 1])
        assert poly.equals(quadratic_form(conic_from_poly(poly), point))

    def test_poly(self):
        assert conic_from_poly(Poly(1 - x * x - y * y)) == UNIT_CIRCLE

    def test_custom_variables(self):
        cx, cy = symbols("cx cy")
        assert conic_from_poly(1 - cx**2 - cy**2, x=cx, y=cy) == UNIT_CIRCLE


class TestConicThroughPoints:
    def test_euclidean_points_no_3_collinear(self):
        p1, p2, p3, p4, p5 = (1, 2), (2, 3), (3, 5), (5, 8), (8, 13)
        conic = conic_through_points(p1, p2, p3, p4, p5)
        for p in p1, p2, p3, p4, p5:
            assert conic_contains_point(conic, p)

    def test_line_pair(self):
        p1, p2, p3, p4, p5 = (0, 0), (1, 0), (0, 1), (-1, 0), (0, -1)
        conic = conic_through_points(p1, p2, p3, p4, p5)
        assert is_nonzero_multiple(conic, line_pair_conic(X_AXIS, Y_AXIS))

    def test_four_collinear_points(self):
        p1, p2, p3, p4, p5 = (0, 0), (1, 0), (2, 0), (3, 0), (0, 1)
        conic = conic_through_points(p1, p2, p3, p4, p5)
        assert conic.is_zero_matrix

    def test_coincident_points(self):
        p1, p2, p3, p4, p5 = (0, 0), (0, 0), (1, 0), (0, 1), (1, 1)
        conic = conic_through_points(p1, p2, p3, p4, p5)
        assert conic.is_zero_matrix


class TestConicsFromPointsAndTangent:
    # The vertices of a convex quadrilateral, no three of them collinear.
    convex_quadrilateral = (0, 0), (0, 2), (1, 4), (2, 2)

    def assert_solutions(self, conics: tuple[Conic, Conic], tangent: Line):
        for conic in conics:
            assert conic.is_zero_matrix is False
            for p in self.convex_quadrilateral:
                assert conic_contains_point(conic, p)
            assert is_tangent(conic, tangent)

    def test_all_points_on_one_side(self):
        tangent = Matrix([1, 1, 1])  # x + y + 1 = 0
        conics = conics_from_points_and_tangent(*self.convex_quadrilateral, tangent)
        self.assert_solutions(conics, tangent)
        for conic in conics:
            assert is_real_matrix(conic)
            assert is_nondegenerate(conic)
        assert is_nonzero_multiple(*conics) is False

    def test_tangent_separates_points(self):
        tangent = Matrix([1, 1, -1])  # x + y = 1, only (0, 0) on the negative side
        conics = conics_from_points_and_tangent(*self.convex_quadrilateral, tangent)
        conic1, conic2 = map(expand, conics)
        self.assert_solutions((conic1, conic2), tangent)
        assert is_real_matrix(conic1) is False
        assert is_nondegenerate(conic1)
        assert is_nonzero_multiple(conic1, conic2.conjugate())

    def test_tangent_through_point(self):
        tangent = line_through_point(self.convex_quadrilateral[0], direction=(1, 0))
        conics = conics_from_points_and_tangent(*self.convex_quadrilateral, tangent)
        self.assert_solutions(conics, tangent)
        assert is_nondegenerate(conics[0])
        assert is_nonzero_multiple(*conics)

    def test_tangent_through_diagonal_point(self):
        p1, p2, p3, p4 = self.convex_quadrilateral
        opposite_sides = line_between(p1, p2), line_between(p3, p4)
        tangent = line_between(line_x_line(*opposite_sides), (1, 0))
        conics = conics_from_points_and_tangent(*self.convex_quadrilateral, tangent)
        self.assert_solutions(conics, tangent)
        line_pair, conic = sorted(conics, key=lambda c: is_nondegenerate(c) is True)
        assert is_nonzero_multiple(line_pair, line_pair_conic(*opposite_sides))
        assert is_nondegenerate(conic)

    def test_tangent_through_two_diagonal_points(self):
        p1, p2, p3, p4 = self.convex_quadrilateral
        sides1 = line_between(p1, p2), line_between(p3, p4)
        sides2 = line_between(p1, p4), line_between(p2, p3)
        tangent = line_between(line_x_line(*sides1), line_x_line(*sides2))
        conics = conics_from_points_and_tangent(*self.convex_quadrilateral, tangent)
        expected = [line_pair_conic(*sides1), line_pair_conic(*sides2)]
        assert are_projective_sets_equal(conics, expected)

    def test_three_collinear_points(self):
        tangent = horizontal_line(-1)
        conics = conics_from_points_and_tangent((0, 0), (1, 1), (2, 2), (3, 0), tangent)
        collinear_line = line_between((0, 0), (1, 1))
        line_pair = line_pair_conic(
            collinear_line, line_between((3, 0), line_x_line(collinear_line, tangent))
        )
        assert is_nonzero_multiple(conics[0], line_pair)
        assert is_nonzero_multiple(conics[1], line_pair)

    def test_point_on_tangent_collinear_with_two_points(self):
        tangent = vertical_line(2)
        conics = conics_from_points_and_tangent((0, 0), (3, 0), (1, 1), (2, 2), tangent)
        line_pair = line_pair_conic(
            line_between((0, 0), (1, 1)), line_between((3, 0), (2, 2))
        )
        assert is_nonzero_multiple(conics[0], line_pair)
        assert is_nonzero_multiple(conics[1], line_pair)

    def test_point_on_tangent_off_the_line_of_three_points(self):
        tangent = vertical_line(3)
        conics = conics_from_points_and_tangent((0, 0), (1, 1), (2, 2), (3, 0), tangent)
        line_pair = line_pair_conic(line_between((0, 0), (1, 1)), tangent)
        assert is_nonzero_multiple(conics[0], line_pair)
        assert is_nonzero_multiple(conics[1], line_pair)

    def test_two_points_on_tangent(self):
        tangent = horizontal_line(0)
        conics = conics_from_points_and_tangent((0, 0), (1, 2), (3, 0), (4, 1), tangent)
        line_pair = line_pair_conic(line_between((1, 2), (4, 1)), tangent)
        assert is_nonzero_multiple(conics[0], line_pair)
        assert is_nonzero_multiple(conics[1], line_pair)

    def test_three_points_on_tangent(self):
        tangent = horizontal_line(0)
        conics = conics_from_points_and_tangent((0, 0), (1, 0), (2, 0), (0, 1), tangent)
        assert conics[0].is_zero_matrix
        assert conics[1].is_zero_matrix

    def test_four_collinear_points(self):
        tangent = horizontal_line(-1)
        conics = conics_from_points_and_tangent((0, 0), (1, 1), (2, 2), (3, 3), tangent)
        assert conics[0].is_zero_matrix
        assert conics[1].is_zero_matrix

    def test_coincident_points(self):
        tangent = horizontal_line(-1)
        conics = conics_from_points_and_tangent((0, 0), (4, 1), (0, 0), (1, 3), tangent)
        assert conics[0].is_zero_matrix
        assert conics[1].is_zero_matrix


class TestConicFromFocusAndDirectrix:
    def test_focus_off_directrix(self):
        focus = Matrix([2, 5, 1])
        directrix = Matrix([1, -1, 0])  # y = x

        conic = conic_from_focus_and_directrix(focus, directrix, 0)
        assert is_finite_point_conic(conic)
        assert conic_contains_point(conic, focus)

        conic = conic_from_focus_and_directrix(focus, directrix, Rational(1, 2))
        assert is_ellipse(conic)

        conic = conic_from_focus_and_directrix(focus, directrix, 2 * I)
        assert is_imaginary_ellipse(conic)

        conic = conic_from_focus_and_directrix(focus, directrix, 1)
        assert is_parabola(conic)

        conic = conic_from_focus_and_directrix(focus, directrix, 2)
        assert is_hyperbola(conic)
        assert is_rectangular_hyperbola(conic) is False

        conic = conic_from_focus_and_directrix(focus, directrix, sqrt(2))
        assert is_rectangular_hyperbola(conic)

    def test_negative_eccentricity(self):
        focus = Matrix([2, 5, 1])
        directrix = Matrix([1, -1, 0])
        conic1 = conic_from_focus_and_directrix(focus, directrix, 2)
        conic2 = conic_from_focus_and_directrix(focus, directrix, -2)
        assert conic1 == conic2

    def test_focus_on_directrix_point_conic(self):
        focus = Matrix([3, 3, 1])
        directrix = Matrix([1, -1, 0])  # y = x

        conic = conic_from_focus_and_directrix(focus, directrix, 0)
        assert is_finite_point_conic(conic)
        assert conic_contains_point(conic, focus)

        conic = conic_from_focus_and_directrix(focus, directrix, Rational(1, 2))
        assert is_finite_point_conic(conic)
        assert conic_contains_point(conic, focus)

        conic = conic_from_focus_and_directrix(focus, directrix, 2 * I)
        assert is_finite_point_conic(conic)
        assert conic_contains_point(conic, focus)

    def test_focus_on_directrix_double_line(self):
        focus = Matrix([3, 3, 1])
        directrix = Matrix([1, -1, 0])  # y = x
        conic = conic_from_focus_and_directrix(focus, directrix, 1)
        line = perpendicular_line(directrix, focus)
        assert is_nonzero_multiple(conic, double_line_conic(line))

    def test_focus_on_directrix_crossing_lines(self):
        focus = (3, 0)
        conic = conic_from_focus_and_directrix(focus, X_AXIS, sqrt(5))
        # 5·y² = (x-3)² + y²  ⇔  y = ±(x-3)/2
        line1 = line_through_point(focus, direction=(2, 1))
        line2 = line_through_point(focus, direction=(2, -1))
        assert is_nonzero_multiple(conic, line_pair_conic(line1, line2))

    def test_focus_on_directrix_perpendicular_lines(self):
        focus = Matrix([3, 3, 1])
        directrix = Matrix([1, -1, 0])  # y = x
        conic = conic_from_focus_and_directrix(focus, directrix, sqrt(2))
        line1 = line_through_point(focus, direction=(1, 0))
        line2 = line_through_point(focus, direction=(0, 1))
        assert is_nonzero_multiple(conic, line_pair_conic(line1, line2))

    def test_ideal_directrix(self):
        focus = Matrix([2, 5, 1])

        conic = conic_from_focus_and_directrix(focus, IDEAL_LINE, 0)
        assert conic == ZERO_CONIC

        conic = conic_from_focus_and_directrix(focus, IDEAL_LINE, 2)
        assert is_nonzero_multiple(conic, DOUBLE_IDEAL_LINE)

        conic = conic_from_focus_and_directrix(focus, IDEAL_LINE, 2 * I)
        assert is_nonzero_multiple(conic, DOUBLE_IDEAL_LINE)

    def test_ideal_focus(self):
        focus = ideal_point(1, 1)
        directrix = Matrix([1, -1, 0])
        conic = conic_from_focus_and_directrix(focus, directrix, 2)
        assert conic.has(nan)

    def test_infinite_eccentricity(self):
        focus = Matrix([2, 5, 1])
        directrix = Matrix([1, -1, 0])
        conic = conic_from_focus_and_directrix(focus, directrix, oo)
        assert conic.has(nan)


class TestEccentricity:
    def test_symbolic_conic_from_focus_and_directrix(self):
        focus = ORIGIN
        directrix = Matrix(symbols("a:c", positive=True))
        ecc = Symbol("e", positive=True)
        conic = conic_from_focus_and_directrix(focus, directrix, ecc)
        assert ecc == eccentricity(conic).simplify()
        assert ecc == eccentricity(conic * -2).simplify()

    def test_symbolic_imaginary_ellipse_from_focus_and_directrix(self):
        focus = ORIGIN
        directrix = Matrix(symbols("a:c", positive=True))
        ecc = -Symbol("e", positive=True) * I
        ellipse = conic_from_focus_and_directrix(focus, directrix, ecc)
        assert eccentricity(ellipse).simplify() == ecc
        assert eccentricity(ellipse * -2).simplify() == ecc

    def test_numeric_imaginary_ellipse(self):
        imaginary_ellipse = ellipse((1, 2), 4 * I, 5 * I)
        assert eccentricity(imaginary_ellipse) == -3 * I / 4
        assert eccentricity(imaginary_ellipse * -2) == -3 * I / 4

    def test_symbolic_circle(self):
        center = symbols("x y", real=True)
        radius = Symbol("r", real=True)
        assert eccentricity(circle(center, r=radius)) == 0
        assert eccentricity(circle(center, r=radius) * -2) == 0

    def test_numeric_parabola(self):
        assert eccentricity(PARABOLA) == 1
        assert eccentricity(PARABOLA * -2) == 1

    def test_symbolic_parabola(self):
        focus = ORIGIN
        directrix = Matrix(symbols("a:c", positive=True))
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        assert eccentricity(parabola) == 1
        assert eccentricity(parabola * -2) == 1

    def test_numeric_rectangular_hyperbola(self):
        hyperbola = conic_from_poly(x * y - 5)
        assert eccentricity(hyperbola) == sqrt(2)
        assert eccentricity(hyperbola * -2) == sqrt(2)

    def test_numeric_degenerate_conic(self):
        conic = line_pair_conic(X_AXIS, Matrix([24, 7, 0]))
        eccentricities = [eccentricity(conic), eccentricity(-conic)]
        assert sorted(eccentricities) == [Rational(5, 4), Rational(5, 3)]

    def test_symbolic_ellipse(self):
        focus = ORIGIN
        directrix = Matrix(symbols("a:c", positive=True))
        ecc = Rational(1, 2)
        ellipse = conic_from_focus_and_directrix(focus, directrix, ecc)
        assert eccentricity(ellipse).factor() == ecc
        assert eccentricity(-ellipse).factor() == ecc

    def test_symbolic_point_conic(self):
        focus = ORIGIN
        directrix = Matrix(symbols("a:c", positive=True))
        ecc = Rational(1, 2)
        ellipse = conic_from_focus_and_directrix(focus, directrix, ecc)
        point_conic = shrink_conic_to_zero(ellipse)
        ecc1 = eccentricity(point_conic).doit(simplifier=factor)
        ecc2 = eccentricity(-point_conic).doit(simplifier=factor)
        assert ecc1.cancel() == ecc2.cancel() == ecc

    def test_symbolic_zero_radius_circle(self):
        zero_circle = circle(symbols("x y"), r=0)
        assert eccentricity(zero_circle) == 0

    def test_parallel_lines(self):
        assert eccentricity(PARALLEL_LINES) == 1
        assert eccentricity(-PARALLEL_LINES) == 1

    def test_double_line(self):
        assert eccentricity(DOUBLE_FINITE_LINE) == 1
        assert eccentricity(-DOUBLE_FINITE_LINE) == 1

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_linear_eccentricity(self, conic: Conic):
        e = linear_eccentricity(conic) / primary_radius(conic)
        assert eccentricity(conic).equals(e)

    @pytest.mark.parametrize("conic", sample_conics(degenerate=False, circular=False))
    def test_from_latus_rectum(self, conic: Conic):
        e = latus_rectum(conic) / (2 * focal_parameter(conic))
        assert eccentricity(conic).equals(e)

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_center_directrix_distance(self, conic: Conic):
        e = primary_radius(conic) / center_directrix_distance(conic)
        assert eccentricity(conic).equals(e)

    @pytest.mark.parametrize("scale", [1, -2])
    @pytest.mark.parametrize("conic", sample_conics())
    def test_from_eigenvalues(self, conic: Conic, scale: int):
        scaled = conic * scale
        e2 = 1 - focal_eigenvalue(scaled) / conjugate_eigenvalue(scaled)
        assert (eccentricity(scaled) ** 2).equals(e2)


class TestFocalParameter:
    # The focus-directrix distance is |3 + 8 + 5| / 5
    focus = (1, 2)
    directrix = Matrix([3, 4, 5])

    def test_ellipse(self):
        conic = conic_from_focus_and_directrix(
            self.focus, self.directrix, Rational(1, 2)
        )
        assert focal_parameter(conic) == Rational(16, 5)
        assert focal_parameter(conic * -2) == Rational(16, 5)

    def test_parabola(self):
        conic = conic_from_focus_and_directrix(self.focus, self.directrix, 1)
        assert focal_parameter(conic) == Rational(16, 5)
        assert focal_parameter(conic * -2) == Rational(16, 5)

    def test_hyperbola(self):
        conic = conic_from_focus_and_directrix(self.focus, self.directrix, 3)
        # The directrix lies between the center and the focus
        assert focal_parameter(conic) == Rational(-16, 5)
        assert focal_parameter(conic * -2) == Rational(-16, 5)

    def test_imaginary_ellipse(self):
        conic = conic_from_focus_and_directrix(self.focus, self.directrix, -I / 2)
        assert focal_parameter(conic) == Rational(-16, 5)
        assert focal_parameter(conic * -2) == Rational(-16, 5)

    def test_circle(self):
        assert focal_parameter(CIRCLE) == zoo
        assert focal_parameter(IMAGINARY_UNIT_CIRCLE) == zoo

    def test_degenerate_conic(self):
        assert focal_parameter(FINITE_POINT_CONIC) == 0
        assert focal_parameter(point_conic((2, 1, 0))) == 0
        assert focal_parameter(CROSSING_LINES) == 0
        assert focal_parameter(line_pair_conic(X_AXIS, IDEAL_LINE)) == nan
        assert focal_parameter(ZERO_RADIUS_CIRCLE) == nan

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_radii(self, conic: Conic):
        fp = secondary_radius(conic) ** 2 / linear_eccentricity(conic)
        assert focal_parameter(conic).equals(fp)

    def test_from_focal_length(self):
        assert focal_parameter(PARABOLA) == 2 * focal_length(PARABOLA)

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_center_directrix_distance(self, conic: Conic):
        fp = center_directrix_distance(conic) - linear_eccentricity(conic)
        assert focal_parameter(conic).equals(fp)


class TestFocalLength:
    focus = (1, 2)
    directrix = Matrix([3, 4, 5])
    abs_fp = Rational(16, 5)  # focus-directrix distance: (3·1 + 4·2 + 5) / √(3² + 4²)

    @pytest.mark.parametrize(
        ("ecc", "focal_param"),
        [
            pytest.param(S.Half, abs_fp, id="ellipse"),
            pytest.param(1, abs_fp, id="parabola"),
            pytest.param(3, -abs_fp, id="hyperbola"),
            pytest.param(-I / 2, -abs_fp, id="imaginary ellipse"),
        ],
    )
    def test_from_focus_and_directrix(self, ecc: Expr, focal_param: Expr):
        conic = conic_from_focus_and_directrix(self.focus, self.directrix, ecc)
        assert eccentricity(conic) == ecc
        assert focal_parameter(conic) == focal_param
        # focal length = focal param · ecc / (ecc + 1)
        expected = focal_param * ecc / (ecc + 1)
        assert focal_length(conic).equals(expected)
        assert focal_length(conic * -2).equals(expected)

    def test_imaginary_ellipse_radii(self):
        conic = ellipse((1, 2), 4 * I, 5 * I)
        # primary radius - linear eccentricity = 4i - 3
        assert focal_length(conic).simplify() == -3 + 4 * I
        assert focal_length(-2 * conic).simplify() == -3 + 4 * I

    def test_rotated_ellipse(self):
        # primary radius - linear eccentricity = 5 - 4
        conic = ellipse((6, 5), 5, 3, r1_direction=(2, 1))
        assert focal_length(conic) == 1

    def test_circle(self):
        assert focal_length(circle((1, 2), r=3)) == 3
        assert focal_length(IMAGINARY_UNIT_CIRCLE) == I

    def test_point_conic(self):
        assert focal_length(FINITE_POINT_CONIC) == 0
        assert focal_length(point_conic((2, 1, 0))) == 0
        assert focal_length(ZERO_RADIUS_CIRCLE) == 0

    def test_line_pair_conic(self):
        assert focal_length(CROSSING_LINES) == 0
        assert focal_length(line_pair_conic(X_AXIS, IDEAL_LINE)) == nan
        assert focal_length(DOUBLE_IDEAL_LINE) == nan

    @pytest.mark.parametrize("conic", sample_conics(circular=False))
    def test_from_focal_parameter(self, conic: Conic):
        e = eccentricity(conic)
        fl = focal_parameter(conic) * e / (e + 1)
        assert focal_length(conic).equals(fl)

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_radius(self, conic: Conic):
        fl = primary_radius(conic) - linear_eccentricity(conic)
        assert focal_length(conic).equals(fl)

    def test_from_focal_parameter_of_parabola(self):
        assert focal_length(PARABOLA) == focal_parameter(PARABOLA) / 2


class TestLatusRectum:
    focus = (1, 2)
    directrix = Matrix([3, 4, 5])
    abs_fp = Rational(16, 5)  # = (3·1 + 4·2 + 5) / √(3² + 4²)

    def test_ellipse(self):
        conic = conic_from_focus_and_directrix(self.focus, self.directrix, S.Half)
        # latus rectum = 2 · focal param · ecc
        assert latus_rectum(conic) == 2 * self.abs_fp * S.Half
        assert latus_rectum(conic * -2) == 2 * self.abs_fp * S.Half

    def test_parabola(self):
        conic = conic_from_focus_and_directrix(self.focus, self.directrix, 1)
        # latus rectum = 2 · focal param · ecc
        assert latus_rectum(conic) == latus_rectum(conic * -2) == 2 * self.abs_fp * 1

    def test_hyperbola(self):
        conic = conic_from_focus_and_directrix(self.focus, self.directrix, 3)
        # latus rectum = 2 · focal param · ecc; focal param is negative
        assert latus_rectum(conic) == latus_rectum(conic * -2) == 2 * -self.abs_fp * 3

    def test_symbolic_conic_from_focus_and_directrix(self):
        a, b, c, ecc = symbols("a:c, ecc", positive=True)
        directrix = Matrix([a, b, c])
        conic = conic_from_focus_and_directrix(ORIGIN, directrix, ecc)
        expected = 2 * point_line_distance(ORIGIN, directrix) * ecc
        # The square roots don't simplify; compare the squares instead.
        assert (latus_rectum(conic) ** 2).factor() == expected**2

    def test_ellipse_from_radii(self):
        r1 = Symbol("r1", positive=True)
        r2 = r1 + Symbol("d", positive=True)
        conic = ellipse((1, 2), r1, r2)
        assert (latus_rectum(conic) ** 2).factor() == (2 * r1**2 / r2) ** 2

    def test_hyperbola_from_poly(self):
        a, b = symbols("a b", positive=True)
        hyperbola = conic_from_poly(x**2 / a**2 - y**2 / b**2 - 1)
        assert latus_rectum(hyperbola).simplify() == -2 * b**2 / a

    def test_parabola_from_poly(self):
        p = Symbol("p", positive=True)
        # Focus (0, p/2), directrix y = -p/2
        parabola = conic_from_poly(x**2 - 2 * p * y)
        assert latus_rectum(parabola).simplify() == 2 * p

    def test_imaginary_ellipse(self):
        r1, r2 = 3 * I, 5 * I
        conic = ellipse(ORIGIN, r1, r2)
        assert latus_rectum(conic) == latus_rectum(conic * -2) == 2 * r2**2 / r1

    def test_circle(self):
        r = Symbol("r", positive=True)
        assert latus_rectum(circle((1, 2), r=r)) == 2 * r
        assert latus_rectum(IMAGINARY_UNIT_CIRCLE) == 2 * I

    def test_point_conic(self):
        assert latus_rectum(FINITE_POINT_CONIC) == 0
        assert latus_rectum(point_conic((2, 1, 0))) == 0
        assert latus_rectum(ZERO_RADIUS_CIRCLE) == 0

    def test_crossing_lines(self):
        assert latus_rectum(CROSSING_LINES) == 0

    def test_parallel_lines(self):
        assert latus_rectum(PARALLEL_LINES) == 0

    def test_double_line(self):
        assert latus_rectum(DOUBLE_FINITE_LINE) == 0

    def test_conic_containing_ideal_line(self):
        assert latus_rectum(line_pair_conic(X_AXIS, IDEAL_LINE)) == nan
        assert latus_rectum(DOUBLE_IDEAL_LINE) == nan
        assert latus_rectum(ZERO_CONIC) == nan

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_radii(self, conic: Conic):
        lr = 2 * secondary_radius(conic) ** 2 / primary_radius(conic)
        assert latus_rectum(conic).equals(lr)

    @pytest.mark.parametrize("conic", sample_conics(degenerate=False, circular=False))
    def test_from_focal_parameter(self, conic: Conic):
        lr = 2 * focal_parameter(conic) * eccentricity(conic)
        assert latus_rectum(conic).equals(lr)


class TestFocalAxis:
    def test_conic_from_focus_and_directrix(self):
        focus = (0, 0)
        directrix = Matrix(symbols("a:c", positive=True))
        ecc = Symbol("e", positive=True)
        conic = conic_from_focus_and_directrix(focus, directrix, ecc)
        expected = perpendicular_line(directrix, focus)
        axis = focal_axis(conic).applyfunc(
            lambda coord: (
                coord.expand()
                .factor()
                .rewrite(log)
                .factor(deep=True)
                .rewrite(exp)
                .factor()
            ),
        )
        assert is_nonzero_multiple(axis, expected)

    def test_symbolic_circle(self):
        symbolic_circle = circle(symbols("x y"), r=Symbol("r"))
        assert focal_axis(symbolic_circle).is_zero_matrix

    def test_ellipse(self):
        rotated_ellipse = ellipse((6, 5), 4, 3, r1_direction=(2, 1))
        expected = line_through_point((6, 5), direction=(2, 1))
        assert is_nonzero_multiple(focal_axis(rotated_ellipse), expected)

    def test_zero_ellipse(self):
        r1_direction = symbols("x y", nonzero=True)
        rotated_ellipse = ellipse((4, 3), 2, 1, r1_direction=r1_direction)
        ellipse_axis = focal_axis(rotated_ellipse)
        point_conic = shrink_conic_to_zero(rotated_ellipse)
        point_conic_axis = focal_axis(point_conic)
        assert ellipse_axis == point_conic_axis

    def test_line_pair(self):
        # Normal vectors of integer length keep the focal axis rational.
        line1 = Matrix([3, 4, 5])
        line2 = Matrix([5, 12, 6])
        assert is_nonzero_multiple(
            focal_axis(line_pair_conic(line1, line2)),
            angle_bisector(line1, line2),
        )
        assert is_nonzero_multiple(
            focal_axis(line_pair_conic(line1, -line2)),
            angle_bisector(line1, -line2),
        )

    def test_parallel_lines(self):
        line1 = Matrix([3, 4, 5])
        line2 = Matrix([3, 4, 6])
        center_line = Matrix([6, 8, 11])
        line_pair = line_pair_conic(line1, line2)
        assert is_nonzero_multiple(focal_axis(line_pair), center_line)
        assert is_nonzero_multiple(focal_axis(-line_pair), center_line)

    def test_double_line(self):
        line = Matrix([3, 4, 5])
        assert is_nonzero_multiple(focal_axis(double_line_conic(line)), line)
        assert is_nonzero_multiple(focal_axis(-double_line_conic(line)), line)

    def test_point_conic(self):
        r1_direction = (2, 1, 0)
        rotated_ellipse = ellipse((6, 5), 4, 3, r1_direction=r1_direction)
        point = shrink_conic_to_zero(rotated_ellipse)
        expected = line_through_point((6, 5), direction=r1_direction)
        assert is_nonzero_multiple(focal_axis(point), expected)
        assert is_nonzero_multiple(focal_axis(-point), expected)


class TestConjugateAxis:
    def test_symbolic_circle(self):
        symbolic_circle = circle(symbols("x y"), r=Symbol("r"))
        assert conjugate_axis(symbolic_circle).is_zero_matrix

    def test_ellipse(self):
        rotated_ellipse = ellipse((6, 5), 4, 3, r1_direction=(2, 1))
        expected = line_through_point((6, 5), direction=(-1, 2))
        assert is_nonzero_multiple(conjugate_axis(rotated_ellipse), expected)

    def test_hyperbola(self):
        rotated_hyperbola = ellipse((6, 5), 4, 3 * I, r1_direction=(2, 1))
        expected = line_through_point((6, 5), direction=(-1, 2))
        assert is_nonzero_multiple(conjugate_axis(rotated_hyperbola), expected)

    def test_parabola(self):
        assert is_nonzero_multiple(conjugate_axis(PARABOLA), IDEAL_LINE)

    @pytest.mark.parametrize(
        "conic",
        [
            ELLIPSE,
            HYPERBOLA,
            IMAGINARY_ELLIPSE,
            PARABOLA,
            FINITE_POINT_CONIC,
            CROSSING_LINES,
        ],
    )
    def test_intersects_focal_axis_at_center(self, conic: Conic):
        intersection = line_x_line(focal_axis(conic), conjugate_axis(conic))
        assert is_nonzero_multiple(intersection, projective_conic_center(conic))

    def test_point_conic(self):
        rotated_ellipse = ellipse((6, 5), 4, 3, r1_direction=(2, 1))
        point = shrink_conic_to_zero(rotated_ellipse)
        expected = conjugate_axis(rotated_ellipse)
        assert is_nonzero_multiple(conjugate_axis(point), expected)
        assert is_nonzero_multiple(conjugate_axis(-point), expected)

    def test_line_pair(self):
        # Normal vectors of integer length keep the conjugate axis rational.
        line1 = Matrix([3, 4, 5])
        line2 = Matrix([5, 12, 6])
        assert is_nonzero_multiple(
            conjugate_axis(line_pair_conic(line1, line2)),
            angle_bisector(line1, -line2),
        )

    def test_parallel_lines(self):
        assert conjugate_axis(PARALLEL_LINES).is_zero_matrix
        assert conjugate_axis(-PARALLEL_LINES).is_zero_matrix
        assert conjugate_axis(DOUBLE_FINITE_LINE).is_zero_matrix

    def test_ideal_point_conic(self):
        assert conjugate_axis(IDEAL_POINT_CONIC).is_zero_matrix

    def test_conic_containing_ideal_line(self):
        assert conjugate_axis(LINE_AND_IDEAL_LINE).is_zero_matrix


def focal_conic_case(
    focus1: tuple[int, int],
    focus2: tuple[int, int],
    radius: Real,
    scale: int,
    id_: str,
):
    """Builds a test case from `conic_from_foci_and_radius`, scaled by `scale`."""
    conic = conic_from_foci_and_radius(focus1, focus2, radius) * scale
    return pytest.param(conic, id=id_)


class TestDirectrices:
    @pytest.mark.parametrize(
        "conic",
        [
            focal_conic_case((1, 2), (4, -2), 5, -2, "ellipse, slope < 0"),
            focal_conic_case((-3, 2), (5, 2), 5, 1, "horizontal ellipse"),
            focal_conic_case((1, -2), (1, 6), 5, -2, "vertical ellipse"),
            *sample_conics(central=True),
        ],
    )
    def test_directrix_of_each_focus(self, conic: Conic):
        """The signed distances of each directrix from the center and its focus are the
        center-directrix distance and the focal parameter.

        This holds for circles (`zoo`), point conics and crossing lines (0), and the
        zero-radius circle (`nan`) too.
        """
        center = conic_center(conic)
        foci = central_conic_foci(conic)
        lines = directrices(conic)
        for f, d in zip(foci, lines, strict=True):
            assert point_line_distance(center, d) == center_directrix_distance(conic)
            assert point_line_distance(f, d) == focal_parameter(conic)

    @pytest.mark.parametrize("conic", [ELLIPSE, HYPERBOLA, IMAGINARY_ELLIPSE])
    def test_polars_of_foci(self, conic: Conic):
        focus1, focus2 = central_conic_foci(conic)
        directrix1, directrix2 = directrices(conic)
        assert is_nonzero_multiple(directrix1, polar_line(conic, focus1))
        assert is_nonzero_multiple(directrix2, polar_line(conic, focus2))

    def test_symbolic_center(self):
        cx, cy = symbols("cx cy", real=True)
        r1, r2 = 5, 3
        c = sqrt(r1**2 - r2**2)
        directrix1, directrix2 = directrices(ellipse((cx, cy), r1, r2))
        assert is_nonzero_multiple(directrix1, vertical_line(cx + r1**2 / c))
        assert is_nonzero_multiple(directrix2, vertical_line(cx - r1**2 / c))

    def test_imaginary_ellipse_directrices_are_real(self):
        directrix1, directrix2 = directrices(IMAGINARY_ELLIPSE)
        assert is_real_matrix(directrix1) is True
        assert is_real_matrix(directrix2) is True

    @pytest.mark.parametrize("scale", [1, -1])
    @pytest.mark.parametrize("conic", [FINITE_POINT_CONIC, CROSSING_LINES])
    def test_double_conjugate_axis(self, conic: Conic, scale: int):
        expected = conjugate_axis(scale * conic)
        directrix1, directrix2 = directrices(scale * conic)
        assert is_nonzero_multiple(directrix1, expected)
        assert is_nonzero_multiple(directrix2, expected)

    def test_ellipse_on_positive_side(self):
        points = [
            *central_conic_vertices(ELLIPSE),
            *central_conic_covertices(ELLIPSE),
        ]
        directrix1, directrix2 = directrices(ELLIPSE)
        for point in points:
            assert point_line_distance(point, directrix1).is_positive
            assert point_line_distance(point, directrix2).is_positive

    def test_hyperbola_branches(self):
        vertex1, vertex2 = central_conic_vertices(HYPERBOLA)
        directrix1, directrix2 = directrices(HYPERBOLA)
        assert point_line_distance(vertex1, directrix1).is_negative
        assert point_line_distance(vertex2, directrix1).is_positive
        assert point_line_distance(vertex2, directrix2).is_negative
        assert point_line_distance(vertex1, directrix2).is_positive

    @pytest.mark.parametrize(
        ("focus", "directrix"),
        [
            ((1, 2), horizontal_line(4)),  # opens downward
            ((1, 2), horizontal_line(0)),  # opens upward
            ((1, 2), vertical_line(3)),  # opens to the left
            ((1, 2), vertical_line(0)),  # opens to the right
            ((1, 2), Matrix([3, 4, 5])),
            ((1, 2), Matrix([4, -3, 5])),
            ((-1, -2), Matrix([3, 4, -5])),
            ((-1, -2), Matrix([4, -3, -5])),
        ],
    )
    def test_parabola(self, focus: tuple[int, int], directrix: Line):
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        directrix1, directrix2 = directrices(parabola)
        # The order is unspecified.
        if is_nonzero_multiple(directrix1, IDEAL_LINE):
            directrix1, directrix2 = directrix2, directrix1
        assert is_positive_multiple(directrix1, parabola_directrix(parabola))
        assert is_nonzero_multiple(directrix2, IDEAL_LINE)

    @pytest.mark.parametrize(
        "conic",
        [
            CIRCLE,
            IMAGINARY_CIRCLE,
            PARALLEL_LINES,
            IDEAL_POINT_CONIC,
            LINE_AND_IDEAL_LINE,
        ],
    )
    def test_double_ideal_line_directrix(self, conic: Conic):
        directrix1, directrix2 = directrices(conic)
        assert is_nonzero_multiple(directrix1, IDEAL_LINE)
        assert is_nonzero_multiple(directrix2, IDEAL_LINE)

    @pytest.mark.parametrize("conic", [ELLIPSE, HYPERBOLA, IMAGINARY_ELLIPSE, PARABOLA])
    def test_symbolic_scale(self, conic: Conic):
        # The scale may be 0, so the lines stay unevaluated.
        scale = Symbol("k", real=True)
        lines = directrices(scale * conic)
        assert not is_explicit_matrix(lines[0])
        assert not is_explicit_matrix(lines[1])

        negative_scale = -2
        directrix1, directrix2 = (
            line.subs(scale, negative_scale).doit() for line in lines
        )
        assert is_explicit_matrix(directrix1)
        assert is_explicit_matrix(directrix2)
        expected1, expected2 = directrices(conic)
        assert is_positive_multiple(directrix1, expected1)
        assert is_positive_multiple(directrix2, expected2)

    @pytest.mark.parametrize(
        "conic",
        [
            ZERO_RADIUS_CIRCLE,
            DOUBLE_FINITE_LINE,
            DOUBLE_IDEAL_LINE,
            ZERO_CONIC,
        ],
    )
    def test_zero_lines(self, conic: Conic):
        assert directrices(conic) == (ZERO_LINE, ZERO_LINE)


class TestDirectrixPairConic:
    @pytest.mark.parametrize("conic", [ELLIPSE, HYPERBOLA, IMAGINARY_ELLIPSE])
    def test_polars_of_foci(self, conic: Conic):
        focus1, focus2 = central_conic_foci(conic)
        polars = line_pair_conic(polar_line(conic, focus1), polar_line(conic, focus2))
        assert is_nonzero_multiple(directrix_pair_conic(conic), polars)

    @pytest.mark.parametrize("conic", sample_conics(central=True))
    def test_central_conic_directrices(self, conic: Conic):
        directrices = line_pair_conic(*central_conic_directrices(conic))
        assert is_nonzero_multiple(directrix_pair_conic(conic), directrices)

    def test_imaginary_ellipse_real_directrices(self):
        directrix1, directrix2 = split_to_lines(directrix_pair_conic(IMAGINARY_ELLIPSE))
        assert is_explicit_matrix(directrix1)
        assert is_explicit_matrix(directrix2)
        assert is_real_matrix(directrix1) is True
        assert is_real_matrix(directrix2) is True

    def test_parabola(self):
        expected = line_pair_conic(parabola_directrix(PARABOLA), IDEAL_LINE)
        assert is_nonzero_multiple(directrix_pair_conic(PARABOLA), expected)

    @pytest.mark.parametrize(
        "conic",
        [
            CIRCLE,
            IMAGINARY_CIRCLE,
            PARALLEL_LINES,
            IDEAL_POINT_CONIC,
            LINE_AND_IDEAL_LINE,
        ],
    )
    def test_double_ideal_line(self, conic: Conic):
        assert is_nonzero_multiple(directrix_pair_conic(conic), DOUBLE_IDEAL_LINE)

    @pytest.mark.parametrize("scale", [1, -1])
    @pytest.mark.parametrize("conic", [FINITE_POINT_CONIC, CROSSING_LINES])
    def test_double_conjugate_axis(self, conic: Conic, scale: int):
        expected = double_line_conic(conjugate_axis(scale * conic))
        assert is_nonzero_multiple(directrix_pair_conic(scale * conic), expected)

    @pytest.mark.parametrize(
        "conic",
        [ZERO_RADIUS_CIRCLE, DOUBLE_FINITE_LINE, ZERO_CONIC],
    )
    def test_zero_matrix(self, conic: Conic):
        assert directrix_pair_conic(conic).is_zero_matrix


class TestIdealPoints:
    def test_xy_hyperbola(self):
        hyperbola = conic_from_poly(x * y)
        points = ideal_points(hyperbola)
        ideal_x = ideal_point(1, 0)
        ideal_y = ideal_point(0, 1)
        assert are_projective_sets_equal(points, [ideal_x, ideal_y])

    def test_unit_hyperbola(self):
        hyperbola = conic_from_poly(x * x - y * y - 1)
        points = ideal_points(hyperbola)
        expected = [ideal_point(1, 1), ideal_point(1, -1)]
        assert are_projective_sets_equal(points, expected)

    def test_parabola(self):
        parabola = conic_from_poly(x * x - y)
        points = ideal_points(parabola)
        assert are_projective_sets_equal(points, [ideal_point(0, 1)] * 2)

    def test_symbolic_circular_conic(self):
        circular = circle(symbols("x y"), r=Symbol("r"))
        assert are_projective_sets_equal(ideal_points(circular), CIRCULAR_POINTS)

    @pytest.mark.parametrize(("r1", "r2"), [(5, 4), (4 * I, 5 * I)])
    def test_axis_aligned_ellipse(self, r1: Expr, r2: Expr):
        points = ideal_points(ellipse((1, 2), r1, r2))
        expected = [ideal_point(r1, I * r2), ideal_point(r1, -I * r2)]
        assert are_projective_sets_equal(points, expected)

    def test_finite_point_conic(self):
        points = ideal_points(shrink_conic_to_zero(ELLIPSE))
        assert are_projective_sets_equal(points, ideal_points(ELLIPSE))

    def test_crossing_lines(self):
        line1, line2 = Matrix([3, 4, 5]), Matrix([5, -12, 6])
        points = ideal_points(line_pair_conic(line1, line2))
        expected = [ideal_point_on_line(line1), ideal_point_on_line(line2)]
        assert are_projective_sets_equal(points, expected)

    @pytest.mark.parametrize("offset", [-6, 5])
    def test_parallel_or_coinciding_lines(self, offset: int):
        line1, line2 = Matrix([3, 4, 5]), Matrix([3, 4, offset])
        points = ideal_points(line_pair_conic(line1, line2))
        assert is_nonzero_multiple(points[0], ideal_point_on_line(line1))
        assert is_nonzero_multiple(points[1], ideal_point_on_line(line1))

    def test_ideal_point_conic(self):
        point = ideal_point(3, 4)
        points = ideal_points(point_conic(point))
        assert is_nonzero_multiple(points[0], point)
        assert is_nonzero_multiple(points[1], point)

    def test_conic_containing_ideal_line(self):
        conic = line_pair_conic(Matrix([1, 2, 3]), IDEAL_LINE)
        assert ideal_points(conic) == (ZERO_POINT, ZERO_POINT)

    def test_hyperbola_radius_formula(self):
        # Workaround for no ideal point support in conic_from_center_and_points
        z = Symbol("z")
        hyperbola = (
            (conic_from_center_and_points((0, 0), (1, 1), (2, 1, z), (1, 3, z)) * z**4)
            .applyfunc(factor)
            .subs(z, 0)
        )

        r1 = primary_radius(hyperbola).factor()
        r2 = secondary_radius(hyperbola).factor()
        dx, dy = direction_to_xy(focal_axis_direction(hyperbola))
        cos_a = dx / sqrt(dx**2 + dy**2).simplify()
        sin_a = dy / sqrt(dx**2 + dy**2).simplify()

        ip1 = ideal_point(r1 * cos_a - I * r2 * sin_a, r1 * sin_a + I * r2 * cos_a)
        ip2 = ideal_point(r1 * cos_a + I * r2 * sin_a, r1 * sin_a - I * r2 * cos_a)

        assert are_projective_sets_equal(ideal_points(hyperbola), [ip1, ip2])


class TestProjectiveConicCenter:
    def test_circle(self):
        center = symbols("x y")
        symbolic_circle = circle(center, r=Symbol("r"))
        assert projective_conic_center(symbolic_circle) == Matrix([*center, 1])

    def test_ellipse(self):
        center = symbols("x y")
        symbolic_ellipse = ellipse(
            center,
            Symbol("r1", positive=True),
            Symbol("r2", positive=True),
            r1_direction=symbols("dx dy", positive=True),
        )
        computed_center = projective_conic_center(symbolic_ellipse).expand()
        assert is_nonzero_multiple(computed_center, Matrix([*center, 1]))

    def test_parabola(self):
        focus = (0, 0)
        directrix = Matrix(symbols("a:c", positive=True))
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        center = projective_conic_center(parabola)
        ideal_point = ideal_points(parabola)[0]
        assert is_nonzero_multiple(center, ideal_point)

    def test_parallel_line_pair(self):
        assert projective_conic_center(PARALLEL_LINES).is_zero_matrix

    def test_euclidean_and_ideal_line(self):
        line = Matrix(symbols("a:c", positive=True))
        line_pair = line_pair_conic(line, IDEAL_LINE)
        assert projective_conic_center(line_pair).is_zero_matrix

    def test_ideal_point_conic(self):
        ideal_point = conic_from_poly(x * x + 1)
        assert projective_conic_center(ideal_point).is_zero_matrix


class TestPolePolar:
    def test_pole_polar_reciprocity(self):
        conic = conic_matrix(*symbols("a:f"))
        pole = Matrix(symbols("x:z"))
        polar = polar_line(conic, pole)
        assert pole_point(conic, polar).equals(pole * conic.det())

    def test_point_on_polar(self):
        conic = conic_matrix(*symbols("a:f"))
        pole: Point = symbols("x:z")
        polar = polar_line(conic, pole)
        point_on_polar = line_x_line(polar, Matrix(symbols("p:r")))
        assert line_contains_point(polar_line(conic, point_on_polar), pole)

    def test_matrix_expr_pole(self):
        conic = conic_matrix(*symbols("a:f"))
        pole = MatrixSymbol("p", 3, 1)
        polar = polar_line(conic, pole)
        assert not is_explicit_matrix(polar)
        assert polar.as_explicit() == conic * pole.as_explicit()

    def test_polar_of_circle_center(self):
        center = (2, 3)
        conic = circle(center, r=4)
        polar = polar_line(conic, center)
        assert is_nonzero_multiple(polar, IDEAL_LINE)

    def test_polar_of_point_on_conic(self):
        hyperbola = conic_from_poly(x * y - 6)
        point = Matrix([3, 2, 1])
        polar = polar_line(hyperbola, point)
        assert point.dot(polar) == 0
        intersections = conic_x_line(hyperbola, polar)
        assert intersections[0] == intersections[1]  # tangent line

    def test_pole_of_line_tangent_to_conic(self):
        conic = circle((0, 0), r=5)
        tangent_line = line_through_point((3, 4), direction=(-4, 3))
        pole = pole_point(conic, tangent_line)
        assert conic_contains_point(conic, pole)

    def test_line_pair_conic(self):
        conic = line_pair_conic(X_AXIS, Y_AXIS)
        # one of the lines
        assert pole_point(conic, X_AXIS).is_zero_matrix
        # concurrent line
        assert pole_point(conic, Matrix([1, 1, 0])).is_zero_matrix
        # any other line
        assert is_nonzero_multiple(pole_point(conic, horizontal_line(1)), ORIGIN)
        assert is_nonzero_multiple(pole_point(conic, Matrix([1, 2, 3])), ORIGIN)
        assert is_nonzero_multiple(pole_point(conic, IDEAL_LINE), ORIGIN)

    def test_point_conic(self):
        conic = circle((3, 2), r=0)
        assert is_nonzero_multiple(pole_point(conic, X_AXIS), (3, 2, 1))
        assert is_nonzero_multiple(pole_point(conic, IDEAL_LINE), (3, 2, 1))
        assert pole_point(conic, horizontal_line(2)).is_zero_matrix

    def test_polar_of_ideal_point(self):
        conic = conic_matrix(*symbols("a:f"))
        center = projective_conic_center(conic)
        ideal_point = (*symbols("x y"), 0)
        assert line_contains_point(polar_line(conic, ideal_point), center)


class TestTangentPairConic:
    def test_general_case(self):
        conic = conic_matrix(1, 2, 3, 4, 5, 6)
        tangents = line_pair_conic(Matrix([1, 2, 3]), Matrix([5, 6, 11]))
        assert is_nonzero_multiple(tangent_pair_conic(conic, (-1, -1)), tangents)

    def test_point_on_conic(self):
        assert is_nonzero_multiple(
            tangent_pair_conic(UNIT_CIRCLE, (0, 1)),
            double_line_conic(horizontal_line(1)),
        )

    def test_point_inside_conic(self):
        assert is_nonzero_multiple(
            tangent_pair_conic(UNIT_CIRCLE, ORIGIN),
            point_conic(ORIGIN),
        )

    def test_ideal_point(self):
        assert is_nonzero_multiple(
            tangent_pair_conic(UNIT_CIRCLE, ideal_point(1, 0)),
            line_pair_conic(horizontal_line(1), horizontal_line(-1)),
        )

    def test_hyperbola_center(self):
        hyperbola = conic_from_poly(x * x - 4 * y * y - 1)
        asymptotes = line_pair_conic(Matrix([1, 2, 0]), Matrix([1, -2, 0]))
        assert is_nonzero_multiple(tangent_pair_conic(hyperbola, ORIGIN), asymptotes)

    def test_point_inside_hyperbola_branch(self):
        hyperbola = conic_from_poly(x * x - y * y - 1)
        tangent_pair = tangent_pair_conic(hyperbola, (3, 0))
        assert is_finite_point_conic(tangent_pair)
        assert conic_contains_point(tangent_pair, (3, 0))

    def test_imaginary_ellipse(self):
        point = [*symbols("x y", nonzero=True), Symbol("z", real=True)]
        tangent_pair = tangent_pair_conic(IMAGINARY_UNIT_CIRCLE, point)
        assert is_point_conic(tangent_pair)
        assert is_nonzero_multiple(point, extract_point(tangent_pair))

    def test_point_conic(self):
        conic = point_conic((1, 2))
        assert is_nonzero_multiple(
            tangent_pair_conic(conic, (4, 6)),
            double_line_conic(line_between((1, 2), (4, 6))),
        )

    def test_line_pair_conic(self):
        conic = line_pair_conic(X_AXIS, Y_AXIS)
        assert is_nonzero_multiple(
            tangent_pair_conic(conic, (1, 2)),
            double_line_conic(line_between(ORIGIN, (1, 2))),
        )

    def test_singular_point_of_line_pair(self):
        conic = line_pair_conic(X_AXIS, Y_AXIS)
        assert tangent_pair_conic(conic, ORIGIN) == ZERO_CONIC

    def test_double_line_conic(self):
        assert tangent_pair_conic(DOUBLE_FINITE_LINE, (1, 2)) == ZERO_CONIC

    def test_zero_conic(self):
        assert tangent_pair_conic(ZERO_CONIC, (1, 2)) == ZERO_CONIC

    def test_symbolic_conic(self):
        conic = conic_matrix(*symbols("a:f"))
        assert is_explicit_matrix(tangent_pair_conic(conic, symbols("x y")))

    def test_symbolic_point_on_circle(self):
        t = Symbol("t", real=True)
        point = (cos(t), sin(t))
        tangent = Matrix([cos(t), sin(t), -1])
        assert is_nonzero_multiple(
            tangent_pair_conic(UNIT_CIRCLE, point).applyfunc(trigsimp),
            double_line_conic(tangent),
        )


class TestTangentsThroughPoint:
    def test_general_case(self):
        conic = conic_matrix(1, 2, 3, 4, 5, 6)
        point = (-1, -1)
        t1, t2 = tangents_through_point(conic, point)
        assert line_contains_point(t1, point)
        assert line_contains_point(t2, point)
        assert is_tangent(conic, t1)
        assert is_tangent(conic, t2)
        assert are_projective_sets_equal([t1, t2], [(1, 2, 3), (5, 6, 11)])

    def test_point_on_conic(self):
        tangents = tangents_through_point(UNIT_CIRCLE, (0, 1))
        assert are_projective_sets_equal(tangents, [horizontal_line(1)] * 2)

    def test_point_inside_conic(self):
        assert are_projective_sets_equal(
            tangents_through_point(UNIT_CIRCLE, ORIGIN),
            [Matrix([1, I, 0]), Matrix([1, -I, 0])],
        )

    def test_ideal_point(self):
        assert are_projective_sets_equal(
            tangents_through_point(UNIT_CIRCLE, ideal_point(1, 0)),
            [horizontal_line(1), horizontal_line(-1)],
        )

    def test_point_inside_hyperbola_branch(self):
        hyperbola = conic_from_poly(x * x - y * y - 1)
        assert are_projective_sets_equal(
            tangents_through_point(hyperbola, (3, 0)),
            [Matrix([1, 2 * sqrt(2) * I, -3]), Matrix([1, -2 * sqrt(2) * I, -3])],
        )

    def test_imaginary_ellipse(self):
        assert are_projective_sets_equal(
            tangents_through_point(IMAGINARY_UNIT_CIRCLE, (2, 0)),
            [Matrix([1, sqrt(5) * I, -2]), Matrix([1, -sqrt(5) * I, -2])],
        )

    def test_line_pair_conic(self):
        conic = line_pair_conic(X_AXIS, Y_AXIS)
        assert are_projective_sets_equal(
            tangents_through_point(conic, (1, 2)),
            [line_between(ORIGIN, (1, 2))] * 2,
        )

    def test_point_conic(self):
        conic = circle((3, 2), r=0)
        assert are_projective_sets_equal(
            tangents_through_point(conic, (1, 1)),
            [Matrix([1, -2, 1])] * 2,
        )

    def test_singular_point_of_line_pair(self):
        conic = line_pair_conic(X_AXIS, Y_AXIS)
        assert tangents_through_point(conic, ORIGIN) == (ZERO_POINT, ZERO_POINT)

    def test_double_line_conic(self):
        tangents = tangents_through_point(DOUBLE_FINITE_LINE, (1, 2))
        assert tangents == (ZERO_POINT, ZERO_POINT)

    def test_zero_conic(self):
        assert tangents_through_point(ZERO_CONIC, (1, 2)) == (ZERO_POINT, ZERO_POINT)

    def test_symbolic_conic(self):
        conic = conic_matrix(*symbols("a:f"))
        tangents = tangents_through_point(conic, (1, 1))
        assert not is_explicit_matrix(tangents[0])
        assert not is_explicit_matrix(tangents[1])

    def test_symbolic_point(self):
        tangents = tangents_through_point(UNIT_CIRCLE, symbols("x y"))
        assert not is_explicit_matrix(tangents[0])
        assert not is_explicit_matrix(tangents[1])
