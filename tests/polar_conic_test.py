import pytest
from sympy import Dummy, Expr, Matrix, S, pi, simplify

from lib.central_conic import (
    central_conic_covertices,
    central_conic_vertices,
    conic_center,
)
from lib.circle import UNIT_CIRCLE
from lib.conic import conic_from_focus_and_directrix, projective_conic_center
from lib.conic_direction import focal_axis_direction
from lib.ellipse import ellipse
from lib.hyperbola import UNIT_HYPERBOLA, hyperbola_from_foci_and_point
from lib.incidence import are_collinear, conic_contains_point
from lib.line import line_through_point
from lib.matrix import conic_matrix, is_nonzero_multiple
from lib.parabola import parabola_direction, parabola_vertex
from lib.point import ORIGIN, centroid, point_to_vec3, point_to_xy
from lib.polar_conic import (
    POLAR_UNIT_CIRCLE,
    PolarStart,
    angle_at_point,
    antipodal_center,
    conic_from_polar_matrix,
    curvature_sign_at_angle,
    ellipse_to_polar_matrix,
    hyperbola_to_polar_matrix,
    parabola_to_polar_matrix,
    point_at_angle,
    polar_conic_center,
    rotate_polar_param,
    tangent_at_angle,
)
from lib.transform import homography_from_samples


class TestAngleAtPoint:
    def test_round_trip(self):
        polar_conic = Matrix([[1, 2, 3], [4, 5, 6], [7, 8, 0]])
        angles = [S.Zero, pi / 4, pi / 2, pi, -pi / 2]
        for angle in angles:
            point = point_at_angle(polar_conic, angle)
            assert angle == angle_at_point(polar_conic, point)
            assert angle == angle_at_point(-polar_conic, point)
            assert angle == angle_at_point(polar_conic, -point)


class TestTangentAtAngle:
    def test_unit_circle(self):
        tangent = tangent_at_angle(POLAR_UNIT_CIRCLE, pi / 4)
        point = point_at_angle(POLAR_UNIT_CIRCLE, pi / 4)
        expected = line_through_point(point, direction=(-1, 1))
        assert is_nonzero_multiple(tangent, expected)


class TestCurvatureSignAtAngle:
    def test_circle(self):
        circle = Matrix.eye(3)
        assert curvature_sign_at_angle(circle, 0) == 1
        assert curvature_sign_at_angle(circle, pi / 2) == 1

    def test_reverse_circle(self):
        circle = Matrix.diag([1, -1, 1])
        assert curvature_sign_at_angle(circle, 0) == -1

    def test_hyperbola(self):
        circle = ((1, 0), (0, 1), (-1, 0), (0, -1))
        hyperbola = ((1, 0), (1, 1, 0), (-1, 0), (1, -1, 0))
        polar_hyperbola = homography_from_samples(circle, hyperbola)
        assert curvature_sign_at_angle(polar_hyperbola, 0) == -1
        assert curvature_sign_at_angle(polar_hyperbola, pi / 2) == 0
        assert curvature_sign_at_angle(polar_hyperbola, pi) == 1
        assert curvature_sign_at_angle(polar_hyperbola, -pi / 2) == 0


class TestPolarConicCenter:
    def test_unit_circle(self):
        assert is_nonzero_multiple(polar_conic_center(POLAR_UNIT_CIRCLE), ORIGIN)

    def test_ellipse(self):
        e = ellipse((1, 2), 3, 4, r1_direction=(5, 6))
        center = polar_conic_center(ellipse_to_polar_matrix(e))
        assert is_nonzero_multiple(center, point_to_vec3(conic_center(e)))

    def test_hyperbola(self):
        focus1, focus2 = Matrix([3, 4, 1]), Matrix([0, 8, 1])
        h = hyperbola_from_foci_and_point(focus1, focus2, (0, 0))
        center = polar_conic_center(hyperbola_to_polar_matrix(h))
        assert is_nonzero_multiple(center, point_to_vec3(centroid(focus1, focus2)))

    def test_parabola(self):
        circle = ((1, 0), (0, 1), (-1, 0), (0, -1))
        parabola = ((0, 0), (1, 1), (0, 1, 0), (-1, 1))
        polar_parabola = homography_from_samples(circle, parabola)
        center = polar_conic_center(polar_parabola)
        assert is_nonzero_multiple(center, Matrix([0, 1, 0]))

    def test_matches_quadratic_form(self):
        polar_conic = Matrix([[1, 2, 3], [4, 5, 6], [7, 8, 0]])
        conic = conic_from_polar_matrix(polar_conic)
        center = polar_conic_center(polar_conic)
        assert is_nonzero_multiple(center, projective_conic_center(conic))


class TestAntipodalCenter:
    @pytest.mark.parametrize("angle", [0, pi / 3, pi / 2])
    def test_secants(self, angle: Expr):
        polar_conic = Matrix([[1, 2, 3], [4, 5, 6], [7, 8, 0]])
        p1 = point_at_angle(polar_conic, angle)
        p2 = point_at_angle(polar_conic, angle + pi)
        assert are_collinear([p1, antipodal_center(polar_conic), p2])

    def test_ellipse(self):
        e = ellipse((1, 2), 3, 4, r1_direction=(5, 6))
        center = antipodal_center(ellipse_to_polar_matrix(e))
        assert is_nonzero_multiple(center, point_to_vec3(conic_center(e)))

    def test_hyperbola(self):
        h = hyperbola_from_foci_and_point((3, 4), (0, 8), (0, 0))
        center = antipodal_center(hyperbola_to_polar_matrix(h))
        assert is_nonzero_multiple(center, focal_axis_direction(h))


class TestConicFromPolarMatrix:
    def test_unit_circle(self):
        assert conic_from_polar_matrix(POLAR_UNIT_CIRCLE) == UNIT_CIRCLE

    def test_five_points(self):
        polar_conic = Matrix([[1, 2, 3], [4, 5, 6], [7, 8, 0]])
        conic = conic_from_polar_matrix(polar_conic)
        assert conic_contains_point(conic, point_at_angle(polar_conic, 0))
        assert conic_contains_point(conic, point_at_angle(polar_conic, pi / 4))
        assert conic_contains_point(conic, point_at_angle(polar_conic, pi / 2))
        assert conic_contains_point(conic, point_at_angle(polar_conic, pi))
        assert conic_contains_point(conic, point_at_angle(polar_conic, -pi / 2))


class TestEllipseToPolarMatrix:
    @pytest.mark.parametrize(
        "start_point",
        [
            PolarStart.HORIZONTAL,
            PolarStart.VERTICAL,
            PolarStart.VERTEX,
            PolarStart.COVERTEX,
        ],
    )
    def test_polar_ellipse_properties(self, start_point: PolarStart):
        e = ellipse((1, 2), 3, 4, r1_direction=(5, 6))
        p = ellipse_to_polar_matrix(e, start=start_point)

        # same ellipse
        assert is_nonzero_multiple(conic_from_polar_matrix(p), e)
        # symmetric
        assert are_collinear(
            [
                point_at_angle(p, 0),
                conic_center(e),
                point_at_angle(p, pi),
            ]
        )
        # z-coordinate is 1
        assert point_at_angle(p, Dummy())[2] == 1
        # counterclockwise
        assert curvature_sign_at_angle(p, 0) == 1

    def test_polar_start_horizontal(self):
        e = ellipse((1, 2), 3, 4, r1_direction=(5, 6))
        p = ellipse_to_polar_matrix(e, start=PolarStart.HORIZONTAL)
        start_point = point_at_angle(p, 0)
        assert start_point[1] == 2

    def test_polar_start_vertical(self):
        e = ellipse((1, 2), 3, 4, r1_direction=(5, 6))
        p = ellipse_to_polar_matrix(e, start=PolarStart.VERTICAL)
        start_point = point_at_angle(p, 0)
        assert start_point[0] == 1

    def test_polar_start_vertex(self):
        e = ellipse((1, 2), 3, 4, r1_direction=(5, 6))
        p = ellipse_to_polar_matrix(e, start=PolarStart.VERTEX)
        start_point = point_at_angle(p, 0)
        vertices = [point_to_xy(v) for v in central_conic_vertices(e)]
        assert point_to_xy(start_point) in vertices

    def test_polar_start_covertex(self):
        e = ellipse((1, 2), 3, 4, r1_direction=(5, 6))
        p = ellipse_to_polar_matrix(e, start=PolarStart.COVERTEX)
        start_point = point_at_angle(p, 0)
        covertices = [point_to_xy(v) for v in central_conic_covertices(e)]
        assert point_to_xy(start_point) in covertices

    def test_covertex_angles(self):
        e = ellipse((1, 2), 3, 4, r1_direction=(5, 6))
        p = ellipse_to_polar_matrix(e, start=PolarStart.VERTEX)
        angles = {angle_at_point(p, v) for v in central_conic_covertices(e)}
        assert angles == {pi / 2, -pi / 2}

    def test_unsupported_polar_start(self):
        e = ellipse((0, 0), 2, 1)
        with pytest.raises(ValueError, match="Unsupported PolarStart"):
            ellipse_to_polar_matrix(e, start=PolarStart.IDEAL_POINT)


class TestHyperbolaToPolarMatrix:
    HYPERBOLA = conic_matrix(1, 2, 3, 4, 5, 6)

    @pytest.mark.parametrize("start", [PolarStart.VERTEX, PolarStart.IDEAL_POINT])
    def test_same_hyperbola(self, start: PolarStart):
        p = hyperbola_to_polar_matrix(self.HYPERBOLA, start=start).applyfunc(simplify)
        rebuilt_hyperbola = conic_from_polar_matrix(p).applyfunc(simplify)
        assert is_nonzero_multiple(rebuilt_hyperbola, self.HYPERBOLA)

    def test_starts_at_vertex(self):
        p = hyperbola_to_polar_matrix(self.HYPERBOLA, start=PolarStart.VERTEX)
        start_point = point_at_angle(p, 0)
        vertices = [point_to_xy(v) for v in central_conic_vertices(self.HYPERBOLA)]
        assert point_to_xy(start_point) in vertices

    @pytest.mark.parametrize("angle", [0, pi / 3, -pi / 4])
    def test_secant_through_center(self, angle: Expr):
        h = hyperbola_from_foci_and_point((3, 4), (0, 8), (0, 0))
        polar_hyperbola = hyperbola_to_polar_matrix(h)
        p1 = point_at_angle(polar_hyperbola, angle)
        p2 = point_at_angle(polar_hyperbola, pi - angle)
        assert are_collinear([p1, conic_center(h), p2])

    def test_starts_at_ideal_point(self):
        h = hyperbola_from_foci_and_point((3, 4), (0, 8), (0, 0))
        p = hyperbola_to_polar_matrix(h, start=PolarStart.IDEAL_POINT)
        start_point = point_at_angle(p, 0)
        assert start_point[2] == 0
        assert conic_contains_point(h, start_point)

    def test_ideal_point_start_matches_rotated_vertex_start(self):
        h = hyperbola_from_foci_and_point((3, 4), (0, 8), (0, 0))
        p = hyperbola_to_polar_matrix(h, start=PolarStart.IDEAL_POINT)
        assert p == rotate_polar_param(hyperbola_to_polar_matrix(h), -pi / 2)

    def test_unsupported_polar_start(self):
        with pytest.raises(ValueError, match="Unsupported PolarStart"):
            hyperbola_to_polar_matrix(UNIT_HYPERBOLA, start=PolarStart.COVERTEX)


class TestParabolaToPolarMatrix:
    FOCUS = (1, 2)
    PARABOLA = conic_from_focus_and_directrix(FOCUS, Matrix([3, 4, 5]), 1)
    POLAR_PARABOLA = parabola_to_polar_matrix(PARABOLA)

    def test_same_parabola(self):
        rebuilt_parabola = conic_from_polar_matrix(self.POLAR_PARABOLA)
        assert is_nonzero_multiple(rebuilt_parabola, self.PARABOLA)

    def test_starts_at_vertex(self):
        start_point = point_at_angle(self.POLAR_PARABOLA, 0)
        assert Matrix(point_to_xy(start_point)) == parabola_vertex(self.PARABOLA)

    def test_ideal_point(self):
        ideal_point = point_at_angle(self.POLAR_PARABOLA, pi)
        assert is_nonzero_multiple(ideal_point, parabola_direction(self.PARABOLA))

    def test_starts_at_ideal_point(self):
        p = parabola_to_polar_matrix(self.PARABOLA, start=PolarStart.IDEAL_POINT)
        assert is_nonzero_multiple(conic_from_polar_matrix(p), self.PARABOLA)
        start_point = point_at_angle(p, 0)
        assert is_nonzero_multiple(start_point, parabola_direction(self.PARABOLA))

    def test_ideal_point_start_matches_rotated_vertex_start(self):
        p = parabola_to_polar_matrix(self.PARABOLA, start=PolarStart.IDEAL_POINT)
        assert p == rotate_polar_param(self.POLAR_PARABOLA, pi)

    def test_secants_through_focus(self):
        focus = point_to_vec3(self.FOCUS)
        assert is_nonzero_multiple(antipodal_center(self.POLAR_PARABOLA), focus)

    @pytest.mark.parametrize("start", [PolarStart.VERTEX, PolarStart.IDEAL_POINT])
    def test_counterclockwise(self, start: PolarStart):
        p = parabola_to_polar_matrix(self.PARABOLA, start=start)
        assert curvature_sign_at_angle(p, pi / 2) == 1

    def test_central_conic(self):
        with pytest.raises(ValueError, match="Central conics are not supported"):
            parabola_to_polar_matrix(UNIT_CIRCLE)

    def test_unsupported_polar_start(self):
        with pytest.raises(ValueError, match="Unsupported PolarStart"):
            parabola_to_polar_matrix(self.PARABOLA, start=PolarStart.COVERTEX)


class TestRotatePolarParam:
    def test_unit_circle(self):
        rotated = rotate_polar_param(POLAR_UNIT_CIRCLE, pi / 4)
        assert conic_from_polar_matrix(rotated) == UNIT_CIRCLE
        assert point_at_angle(rotated, 0) == point_at_angle(POLAR_UNIT_CIRCLE, pi / 4)
        assert point_at_angle(rotated, pi / 4) == point_at_angle(
            POLAR_UNIT_CIRCLE, pi / 2
        )
