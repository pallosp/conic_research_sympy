from typing import TYPE_CHECKING

import pytest
from sympy import Matrix, expand, factor, gcd, nan, symbols

from lib.conic import (
    conic_from_focus_and_directrix,
    conics_from_points_and_tangent,
    focal_length,
    focal_parameter,
    latus_rectum,
    polar_line,
)
from lib.conic_classes import is_complex_parabola, is_parabola
from lib.degenerate_conic import DOUBLE_IDEAL_LINE, line_pair_conic, point_conic
from lib.distance import point_line_distance, point_point_distance
from lib.incidence import conic_contains_point, line_contains_point
from lib.intersection import conic_x_line
from lib.line import (
    IDEAL_LINE,
    are_perpendicular,
    horizontal_line,
    line_between,
    line_normal,
    parallel_line,
)
from lib.matrix import (
    conic_matrix,
    is_nonzero_multiple,
    is_positive_multiple,
    is_real_matrix,
)
from lib.parabola import (
    parabola_axis,
    parabola_direction,
    parabola_directrix,
    parabola_focal_length,
    parabola_focal_param_vector,
    parabola_focal_parameter,
    parabola_focus,
    parabola_latus_rectum,
    parabola_vertex,
    parabolas_through_points,
)
from lib.point import ORIGIN, centroid, ideal_point, perpendicular_foot, point_to_xy
from lib.transform import scale, transform_conic
from tests.sample_conics import (
    CIRCLE,
    DOUBLE_FINITE_LINE,
    HYPERBOLA,
    IDEAL_POINT_CONIC,
    LINE_AND_IDEAL_LINE,
    PARABOLA,
    PARALLEL_LINES,
)
from tests.utils import are_projective_sets_equal, is_explicit_matrix

if TYPE_CHECKING:
    from lib.type_aliases import Conic


class TestParabolasThroughPoints:
    def test_convex_quadrilateral(self):
        points = (0, 0), (4, 1), (5, 6), (1, 3)
        conics = parabolas_through_points(*points)
        for conic in conics:
            for p in points:
                assert conic_contains_point(conic, p)
            assert is_parabola(conic)
            assert is_real_matrix(conic)
        assert is_nonzero_multiple(*conics) is False

    def test_trapezoid(self):
        conics = parabolas_through_points((0, 0), (4, 0), (3, 2), (1, 2))
        line_pair, parabola = sorted(conics, key=lambda c: is_parabola(c) is True)
        parallel_sides = line_pair_conic(horizontal_line(0), horizontal_line(2))
        assert is_nonzero_multiple(line_pair, parallel_sides)
        assert is_parabola(parabola)

    def test_parallelogram(self):
        conics = parabolas_through_points((0, 0), (4, 0), (5, 2), (1, 2))
        horizontal_sides = line_pair_conic(horizontal_line(0), horizontal_line(2))
        slanted_sides = line_pair_conic(
            line_between((0, 0), (1, 2)), line_between((4, 0), (5, 2))
        )
        assert are_projective_sets_equal(conics, [horizontal_sides, slanted_sides])

    def test_concave_quadrilateral(self):
        conics = parabolas_through_points((0, 0), (4, 0), (0, 4), (1, 1))
        conic1, conic2 = map(expand, conics)
        assert is_real_matrix(conic1) is False
        assert is_complex_parabola(conic1)
        assert is_nonzero_multiple(conic1, conic2.conjugate())

    def test_same_as_tangent_to_ideal_line(self):
        # Homogeneous coordinates with different scales and signs.
        points = ((0, 0, 1), (8, 2, 2), (-5, -6, -1), (3, 9, 3))
        parabolas = parabolas_through_points(*points)
        conics = conics_from_points_and_tangent(*points, IDEAL_LINE)
        assert is_nonzero_multiple(parabolas[0], conics[0])
        assert is_nonzero_multiple(parabolas[1], conics[1])

    def test_ideal_point(self):
        points = (0, 0), (4, 1), (1, 3), ideal_point(0, 1)
        parabolas = parabolas_through_points(*points)
        for p in points:
            assert conic_contains_point(parabolas[0], p)
        assert is_parabola(parabolas[0])
        assert is_nonzero_multiple(parabola_direction(parabolas[0]), ideal_point(0, 1))
        assert is_nonzero_multiple(*parabolas)

    def test_three_collinear_points(self):
        conics = parabolas_through_points((0, 0), (1, 1), (2, 2), (3, 0))
        line_pair = line_pair_conic(
            line_between((0, 0), (1, 1)), line_between((3, 0), (4, 1))
        )
        assert is_nonzero_multiple(conics[0], line_pair)
        assert is_nonzero_multiple(conics[1], line_pair)

    def test_ideal_point_collinear_with_two_points(self):
        diagonal_direction = ideal_point(1, 1)
        conics = parabolas_through_points((0, 0), (3, 0), (1, 1), diagonal_direction)
        line_pair = line_pair_conic(
            line_between((0, 0), (1, 1)), line_between((3, 0), (4, 1))
        )
        assert is_nonzero_multiple(conics[0], line_pair)
        assert is_nonzero_multiple(conics[1], line_pair)

    def test_ideal_point_off_the_line_of_three_points(self):
        conics = parabolas_through_points((0, 0), (1, 1), (2, 2), ideal_point(1, 0))
        line_pair = line_pair_conic(line_between((0, 0), (1, 1)), IDEAL_LINE)
        assert is_nonzero_multiple(conics[0], line_pair)
        assert is_nonzero_multiple(conics[1], line_pair)

    def test_two_ideal_points_on_a_side(self):
        conics = parabolas_through_points(
            ideal_point(1, 0), ideal_point(0, 1), (0, 0), (1, 2)
        )
        zero, nonzero = sorted(conics, key=lambda c: c.is_zero_matrix is False)
        line_pair = line_pair_conic(line_between((0, 0), (1, 2)), IDEAL_LINE)
        assert zero.is_zero_matrix
        assert is_nonzero_multiple(nonzero, line_pair)

    def test_two_ideal_points_on_a_diagonal(self):
        conics = parabolas_through_points(
            ideal_point(1, 0), (0, 0), ideal_point(0, 1), (1, 2)
        )
        line_pair = line_pair_conic(line_between((0, 0), (1, 2)), IDEAL_LINE)
        assert is_nonzero_multiple(conics[0], line_pair)
        assert is_nonzero_multiple(conics[1], line_pair)

    def test_three_ideal_points(self):
        conics = parabolas_through_points(
            (0, 0), ideal_point(1, 0), ideal_point(0, 1), ideal_point(1, 1)
        )
        assert conics[0].is_zero_matrix
        assert conics[1].is_zero_matrix

    def test_four_collinear_points(self):
        conics = parabolas_through_points((0, 0), (1, 1), (2, 2), (3, 3))
        assert conics[0].is_zero_matrix
        assert conics[1].is_zero_matrix

    def test_coincident_points(self):
        conics = parabolas_through_points((0, 0), (4, 1), (0, 0), (1, 3))
        assert conics[0].is_zero_matrix
        assert conics[1].is_zero_matrix


class TestParabolaFocusAndDirectrix:
    def test_numeric_parabola(self):
        focus = (6, 5)
        directrix = Matrix([4, 3, 2])
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        assert is_nonzero_multiple(parabola_focus(parabola), (*focus, 1))
        assert is_nonzero_multiple(parabola_directrix(parabola), directrix)

    def test_numeric_parallel_line_pair(self):
        assert parabola_focus(PARALLEL_LINES).is_zero_matrix
        assert is_nonzero_multiple(parabola_directrix(PARALLEL_LINES), IDEAL_LINE)

    def test_numeric_double_line(self):
        assert parabola_focus(DOUBLE_FINITE_LINE).is_zero_matrix
        assert parabola_directrix(DOUBLE_FINITE_LINE).is_zero_matrix

        assert parabola_focus(DOUBLE_IDEAL_LINE).is_zero_matrix
        assert parabola_directrix(DOUBLE_IDEAL_LINE).is_zero_matrix

    def test_numeric_real_plus_ideal_line(self):
        line_pair = line_pair_conic(Matrix([1, 2, 3]), IDEAL_LINE)
        assert parabola_focus(line_pair).is_zero_matrix
        assert is_nonzero_multiple(parabola_directrix(line_pair), IDEAL_LINE)

    def test_numeric_ideal_point_conic(self):
        conic = point_conic([1, 2, 0])
        assert parabola_focus(conic).is_zero_matrix
        assert is_nonzero_multiple(parabola_directrix(conic), IDEAL_LINE)

    def test_symbolic_parabola_focus_at_origin(self):
        focus = (0, 0)
        directrix = Matrix(symbols("a:c", positive=True))
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        assert is_nonzero_multiple(parabola_focus(parabola), ORIGIN)
        assert is_nonzero_multiple(parabola_directrix(parabola), directrix)

    def test_not_a_parabola(self):
        with pytest.raises(ValueError, match="Central conics are not supported"):
            parabola_focus(HYPERBOLA)
        with pytest.raises(ValueError, match="Central conics are not supported"):
            parabola_directrix(HYPERBOLA)

    @pytest.mark.parametrize(
        "parabola",
        [
            PARABOLA,
            -PARABOLA,
            # Built from a directrix whose normal points away from the focus
            conic_from_focus_and_directrix((1, 2), Matrix([-3, -4, -5]), 1),
        ],
    )
    def test_directrix_sign(self, parabola: Conic):
        directrix = parabola_directrix(parabola)
        focus = parabola_focus(parabola)
        vertex = parabola_vertex(parabola)
        focal_parameter = parabola_focal_parameter(parabola)
        assert point_line_distance(focus, directrix) == focal_parameter
        assert point_line_distance(vertex, directrix).is_positive

    def test_pole_polar_relationship(self):
        conic = conic_matrix(*symbols("a:f"))
        focus = parabola_focus(conic)
        directrix = parabola_directrix(conic)
        polar = polar_line(conic, focus).applyfunc(factor)
        assert directrix == polar / gcd(polar.flat())


class TestParabolaVertex:
    def test_numeric_parabola(self):
        focus = (6, 5)
        directrix = Matrix([4, 3, 2])
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        foot = perpendicular_foot(focus, directrix)
        vertex = centroid(focus, foot)
        assert vertex == parabola_vertex(parabola)


class TestParabolaDirection:
    def test_numeric_parabola(self):
        focus = (6, 5)
        directrix = Matrix([4, 3, 2])
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        expected_dir = line_normal(directrix, toward=focus)
        assert is_positive_multiple(parabola_direction(parabola), expected_dir)
        assert is_positive_multiple(parabola_direction(-parabola), expected_dir)

        parabola = transform_conic(parabola, scale(-1))
        expected_dir = -expected_dir
        assert is_positive_multiple(parabola_direction(parabola), expected_dir)
        assert is_positive_multiple(parabola_direction(-parabola), expected_dir)

    def test_not_a_parabola(self):
        with pytest.raises(ValueError, match="Not a parabola"):
            parabola_direction(CIRCLE)
        with pytest.raises(ValueError, match="Not a parabola"):
            parabola_direction(point_conic((1, 2, 0)))


class TestParabolaAxis:
    def test_numeric_parabola(self):
        axis = parabola_axis(PARABOLA)
        assert line_contains_point(axis, parabola_focus(PARABOLA))
        assert are_perpendicular(axis, parabola_directrix(PARABOLA))

    def test_not_a_parabola(self):
        with pytest.raises(ValueError, match="Central conics are not supported"):
            parabola_axis(CIRCLE)

    def test_double_finite_line(self):
        line = Matrix(symbols("a:c"))
        line_pair = line_pair_conic(line, line)
        assert parabola_axis(line_pair).is_zero_matrix

    def test_parallel_lines(self):
        assert parabola_axis(PARALLEL_LINES).is_zero_matrix

    def test_finite_plus_ideal_line(self):
        finite_line = Matrix(symbols("a:c"))
        line_pair = line_pair_conic(finite_line, IDEAL_LINE)
        assert parabola_axis(line_pair).is_zero_matrix


class TestParabolaFocalParameter:
    def test_focal_parameter(self):
        focus = (6, 5)
        directrix = Matrix([4, 3, 2])
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        fp = parabola_focal_parameter(parabola)
        assert fp == point_line_distance(focus, directrix)

    def test_matches_general_formula(self):
        assert parabola_focal_parameter(PARABOLA) == focal_parameter(PARABOLA)

    def test_not_a_parabola(self):
        with pytest.raises(ValueError, match="Central conics are not supported"):
            parabola_focal_parameter(CIRCLE)
        with pytest.raises(ValueError, match="Central conics are not supported"):
            parabola_focal_parameter(HYPERBOLA)

    def test_degenerate(self):
        assert parabola_focal_parameter(PARALLEL_LINES) == 0
        assert parabola_focal_parameter(DOUBLE_FINITE_LINE) == 0
        assert parabola_focal_parameter(IDEAL_POINT_CONIC) == 0
        assert parabola_focal_parameter(DOUBLE_IDEAL_LINE) is nan


class TestParabolaFocalParamVector:
    def test_focus_to_directrix(self):
        focus = Matrix([6, 5])
        directrix = Matrix([4, 3, 2])
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        foot = Matrix(point_to_xy(perpendicular_foot(focus, directrix)))
        assert parabola_focal_param_vector(parabola) == foot - focus
        assert parabola_focal_param_vector(-parabola) == foot - focus

    def test_length(self):
        vector = parabola_focal_param_vector(PARABOLA)
        assert vector.norm() == parabola_focal_parameter(PARABOLA)

    def test_vertex_is_halfway(self):
        focus = Matrix(point_to_xy(parabola_focus(PARABOLA)))
        vector = parabola_focal_param_vector(PARABOLA)
        assert focus + vector / 2 == parabola_vertex(PARABOLA)

    def test_not_a_parabola(self):
        with pytest.raises(ValueError, match="Central conics are not supported"):
            parabola_focal_param_vector(CIRCLE)
        with pytest.raises(ValueError, match="Central conics are not supported"):
            parabola_focal_param_vector(HYPERBOLA)

    def test_degenerate(self):
        zero_vector = Matrix([0, 0])
        assert parabola_focal_param_vector(PARALLEL_LINES) == zero_vector
        assert parabola_focal_param_vector(DOUBLE_FINITE_LINE) == zero_vector
        assert parabola_focal_param_vector(IDEAL_POINT_CONIC) == zero_vector

    def test_contains_ideal_line(self):
        nan_vector = Matrix([nan, nan])
        assert parabola_focal_param_vector(DOUBLE_IDEAL_LINE) == nan_vector
        assert parabola_focal_param_vector(LINE_AND_IDEAL_LINE) == nan_vector


class TestParabolaFocalLength:
    def test_focal_length(self):
        focus = (6, 5)
        directrix = Matrix([4, 3, 2])
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        vertex = parabola_vertex(parabola)
        fl = parabola_focal_length(parabola)
        assert fl == point_point_distance(focus, vertex)

    def test_matches_general_formula(self):
        assert parabola_focal_length(PARABOLA) == focal_length(PARABOLA)

    def test_not_a_parabola(self):
        with pytest.raises(ValueError, match="Central conics are not supported"):
            parabola_focal_length(CIRCLE)

    def test_degenerate(self):
        assert parabola_focal_length(PARALLEL_LINES) == 0
        assert parabola_focal_length(DOUBLE_FINITE_LINE) == 0
        assert parabola_focal_length(IDEAL_POINT_CONIC) == 0
        assert parabola_focal_length(DOUBLE_IDEAL_LINE) is nan


class TestParabolaLatusRectum:
    def test_latus_rectum(self):
        focus = (6, 5)
        directrix = Matrix([4, 3, 2])
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        chord = parallel_line(directrix, focus)
        end1, end2 = conic_x_line(parabola, chord)
        assert is_explicit_matrix(end1)
        assert is_explicit_matrix(end2)
        lr = parabola_latus_rectum(parabola)
        assert lr == point_point_distance(end1, end2)

    def test_matches_general_formula(self):
        assert parabola_latus_rectum(PARABOLA) == latus_rectum(PARABOLA)

    def test_not_a_parabola(self):
        with pytest.raises(ValueError, match="Central conics are not supported"):
            parabola_latus_rectum(CIRCLE)

    def test_degenerate(self):
        assert parabola_latus_rectum(PARALLEL_LINES) == 0
        assert parabola_latus_rectum(DOUBLE_FINITE_LINE) == 0
        assert parabola_latus_rectum(IDEAL_POINT_CONIC) == 0
        assert parabola_latus_rectum(DOUBLE_IDEAL_LINE) is nan
