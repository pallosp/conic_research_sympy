from typing import TYPE_CHECKING

import pytest
from sympy import (
    AppliedPredicate,
    Expr,
    I,
    Matrix,
    MatrixBase,
    Q,
    Rational,
    Symbol,
    cos,
    factor,
    nan,
    pi,
    sin,
    sqrt,
    symbols,
    zoo,
)
from sympy.abc import x, y

from lib.central_conic import (
    center_directrix_distance,
    center_to_covertex_vector,
    center_to_focus_vector,
    center_to_vertex_vector,
    central_conic_covertices,
    central_conic_directrices,
    central_conic_foci,
    central_conic_vertices,
    conic_center,
    conic_from_center_and_points,
    conic_from_foci_and_radius,
    linear_eccentricity,
    primary_radius,
    radius_in_direction,
    secondary_radius,
    shrink_conic_to_zero,
)
from lib.circle import IMAGINARY_UNIT_CIRCLE, UNIT_CIRCLE, circle
from lib.conic import (
    conic_from_focus_and_directrix,
    conic_from_poly,
    eccentricity,
    focal_length,
    focal_parameter,
    ideal_points,
    latus_rectum,
    polar_line,
)
from lib.conic_classes import is_ellipse, is_hyperbola, is_point_conic
from lib.degenerate_conic import (
    ZERO_CONIC,
    line_pair_conic,
    point_conic,
)
from lib.distance import point_line_distance
from lib.ellipse import ellipse
from lib.hyperbola import UNIT_HYPERBOLA
from lib.line import (
    IDEAL_LINE,
    X_AXIS,
    Y_AXIS,
    ZERO_LINE,
    horizontal_line,
    line_normal,
    line_through_point,
    vertical_line,
)
from lib.matrix import is_nonzero_multiple, is_positive_multiple, is_real_matrix
from lib.point import ORIGIN, ideal_point
from lib.transform import scale_xy, transform_conic
from tests.sample_conics import (
    CIRCLE,
    CROSSING_LINES,
    DOUBLE_FINITE_LINE,
    ELLIPSE,
    FINITE_POINT_CONIC,
    HYPERBOLA,
    IMAGINARY_CIRCLE,
    IMAGINARY_ELLIPSE,
    PARABOLA,
    PARALLEL_LINES,
    ZERO_RADIUS_CIRCLE,
    sample_conics,
)
from tests.utils import are_projective_sets_equal

if TYPE_CHECKING:
    from lib.type_aliases import Complex, Conic


class TestConicFromFociAndRadius:
    def test_circle(self):
        center = (1, 2)
        radius = 3
        conic = conic_from_foci_and_radius(center, center, radius)
        assert is_nonzero_multiple(conic, circle(center, r=radius))

    def test_radius_sign_does_not_matter(self):
        conic1 = conic_from_foci_and_radius((1, 2), (3, 4), 5)
        conic2 = conic_from_foci_and_radius((1, 2), (3, 4), -5)
        assert conic1 == conic2


class TestConicFromCenterAndPoints:
    def test_ambiguous_solution(self):
        center = (4, 2)
        p1 = (3, 2)
        p2 = (5, 2)
        p3 = (4, 3)
        conic = conic_from_center_and_points(center, p1, p2, p3)
        assert conic == ZERO_CONIC

    def test_circle_centered_at_origin(self):
        p1 = (3, 4)
        p2 = (4, 3)
        p3 = (5, 0)
        conic = conic_from_center_and_points(ORIGIN, p1, p2, p3)
        assert is_nonzero_multiple(conic, circle(ORIGIN, r=5))

    def test_translated_circle(self):
        center = (1, 3)
        p1 = (4, 7)
        p2 = (5, 6)
        p3 = (6, 3)
        conic = conic_from_center_and_points(center, p1, p2, p3)
        assert is_nonzero_multiple(conic, circle(center, r=5))

    def test_hyperbola_centered_at_origin(self):
        p1 = (1, 6)
        p2 = (2, 3)
        p3 = (3, 2)
        conic = conic_from_center_and_points(ORIGIN, p1, p2, p3)
        assert is_nonzero_multiple(conic, conic_from_poly(x * y - 6))

    def test_parallel_lines(self):
        center = (1, 2)
        p1 = (2, 4)
        p2 = (3, 4)
        p3 = (4, 0)
        conic = conic_from_center_and_points(center, p1, p2, p3)
        assert is_nonzero_multiple(conic, line_pair_conic(X_AXIS, horizontal_line(4)))


class TestConicCenter:
    def test_circle(self):
        x, y, r = symbols("x y r")
        symbolic_circle = circle((x, y), r=r)
        assert conic_center(symbolic_circle) == Matrix([x, y])

    def test_complex_circle(self):
        center = Matrix([1 + I, 2])
        assert conic_center(circle(center, r=I)) == center


class TestSemiAxisLengths:
    def test_circle_radius(self):
        center = symbols("x y")
        r = Symbol("r", nonnegative=True)
        symbolic_circle = circle(center, r=r)
        assert r == primary_radius(symbolic_circle)
        assert r == secondary_radius(symbolic_circle)

    def test_ellipse(self):
        ellipse = transform_conic(UNIT_CIRCLE, scale_xy(2, 3))
        assert primary_radius(ellipse) == 3
        assert primary_radius(-ellipse) == 3
        assert secondary_radius(ellipse) == 2
        assert secondary_radius(-ellipse) == 2

    def test_imaginary_ellipse(self):
        an_ellipse = ellipse((1, 2), 3 * I, 4 * I)
        assert primary_radius(an_ellipse) == 3 * I
        assert primary_radius(-an_ellipse) == 3 * I
        assert secondary_radius(an_ellipse) == 4 * I
        assert secondary_radius(-an_ellipse) == 4 * I

    def test_imaginary_ellipse_from_foci_and_radius(self):
        ellipse = conic_from_foci_and_radius((-3, 0), (3, 0), 4 * I)
        assert primary_radius(ellipse) == 4 * I
        assert secondary_radius(ellipse) == 5 * I

    def test_symbolic_hyperbola(self):
        directrix = Matrix(symbols("a:c", positive=True))
        hyperbola = conic_from_focus_and_directrix((0, 0), directrix, 2)
        assert primary_radius(hyperbola).factor(deep=True).is_real is True
        assert primary_radius(-hyperbola).factor(deep=True).is_real is True
        assert secondary_radius(hyperbola).factor(deep=True).is_real is False
        assert secondary_radius(-hyperbola).factor(deep=True).is_real is False

    def test_parabola(self):
        assert primary_radius(PARABOLA).is_infinite
        assert primary_radius(-PARABOLA).is_infinite
        assert secondary_radius(PARABOLA).is_infinite
        assert secondary_radius(-PARABOLA).is_infinite

    def test_line_pair(self):
        line1 = Matrix(symbols("a:c", real=True))
        line2 = Matrix(symbols("d:f", real=True))
        line_pair = line_pair_conic(line1, line2)
        assert primary_radius(line_pair) == 0
        assert secondary_radius(line_pair) == 0

    def test_finite_point_conic(self):
        zero_circle = circle(symbols("x y", real=True), r=0)
        assert primary_radius(zero_circle) == 0
        assert secondary_radius(zero_circle) == 0

        finite_point_conic = point_conic(symbols("x y", real=True))
        assert primary_radius(finite_point_conic) == 0
        assert secondary_radius(finite_point_conic) == 0

    def test_ideal_point_conic(self):
        ideal_point_conic = point_conic([*symbols("x y"), 0])
        assert primary_radius(ideal_point_conic) == nan
        assert secondary_radius(ideal_point_conic) == nan


class TestPrimaryRadius:
    @pytest.mark.parametrize("conic", sample_conics(central=True))
    def test_from_linear_eccentricity(self, conic: Conic):
        r1 = sqrt(linear_eccentricity(conic) ** 2 + secondary_radius(conic) ** 2)
        assert primary_radius(conic).equals(r1)

    @pytest.mark.parametrize("conic", sample_conics(circular=False))
    def test_from_eccentricity(self, conic: Conic):
        r1 = linear_eccentricity(conic) / eccentricity(conic)
        assert primary_radius(conic).equals(r1)

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_focal_length(self, conic: Conic):
        r1 = linear_eccentricity(conic) + focal_length(conic)
        assert primary_radius(conic).equals(r1)

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_latus_rectum(self, conic: Conic):
        r1 = 2 * secondary_radius(conic) ** 2 / latus_rectum(conic)
        assert primary_radius(conic).equals(r1)

    def test_from_center_directrix_distance(self):
        def r1(conic: Conic) -> Expr:
            return sqrt(center_directrix_distance(conic) * linear_eccentricity(conic))

        assert primary_radius(ELLIPSE).equals(r1(ELLIPSE))
        assert primary_radius(HYPERBOLA).equals(r1(HYPERBOLA))
        assert primary_radius(IMAGINARY_ELLIPSE).equals(r1(IMAGINARY_ELLIPSE))

    def test_from_center_directrix_distance_and_eccentricity(self):
        def r1(conic: Conic) -> Expr:
            return center_directrix_distance(conic) * eccentricity(conic)

        assert primary_radius(ELLIPSE).equals(r1(ELLIPSE))
        assert primary_radius(HYPERBOLA).equals(r1(HYPERBOLA))
        assert primary_radius(IMAGINARY_ELLIPSE).equals(r1(IMAGINARY_ELLIPSE))


class TestSecondaryRadius:
    @pytest.mark.parametrize("conic", sample_conics(central=True))
    def test_from_linear_eccentricity(self, conic: Conic):
        r2 = sqrt(primary_radius(conic) ** 2 - linear_eccentricity(conic) ** 2)
        assert secondary_radius(conic).equals(r2)

    def test_from_focal_parameter(self):
        def r2(conic: Conic) -> Expr:
            return sqrt(focal_parameter(conic) * linear_eccentricity(conic))

        assert secondary_radius(ELLIPSE).equals(r2(ELLIPSE))
        assert secondary_radius(HYPERBOLA).equals(r2(HYPERBOLA))
        assert secondary_radius(IMAGINARY_ELLIPSE).equals(r2(IMAGINARY_ELLIPSE))

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_latus_rectum(self, conic: Conic):
        r2 = sqrt(primary_radius(conic) * latus_rectum(conic) / 2)
        assert secondary_radius(conic).equals(r2)


class TestRadiusInDirection:
    def test_bad_arguments(self):
        with pytest.raises(ValueError, match="exactly one of"):
            radius_in_direction(UNIT_CIRCLE)
        with pytest.raises(ValueError, match="exactly one of"):
            radius_in_direction(UNIT_CIRCLE, angle=0, direction=(1, 0))
        with pytest.raises(ValueError, match="must be a 2D vector or an ideal point"):
            radius_in_direction(UNIT_CIRCLE, direction=(1, 2, 3))

    def test_symbolic_circle(self):
        r = Symbol("r", positive=True)
        symbolic_circle = circle(symbols("x y", real=True), r=r)
        direction = symbols("dx dy", real=True)
        computed_radius = radius_in_direction(symbolic_circle, direction=direction)
        assert r == computed_radius.simplify()

    def test_vertical_ellipse(self):
        v_ellipse = ellipse((1, 2), 3, 4)
        assert radius_in_direction(v_ellipse, direction=Matrix([1, 0])) == 3
        assert radius_in_direction(v_ellipse, direction=ideal_point(0, 1)) == 4

    def test_imaginary_ellipse(self):
        im_ellipse = ellipse((1, 2), 3 * I, 4 * I)
        assert radius_in_direction(im_ellipse, direction=(1, 0)) == 3 * I
        assert radius_in_direction(im_ellipse, direction=(0, 1, 0)) == 4 * I

    def test_radius_at_angle(self):
        vertical_ellipse = ellipse((1, 2), 3, 4)
        assert radius_in_direction(vertical_ellipse, angle=0) == 3
        assert radius_in_direction(vertical_ellipse, angle=pi / 2) == 4


class TestLinearEccentricity:
    def test_symbolic_circle(self):
        symbolic_circle = circle(symbols("x y", real=True), r=Symbol("r", real=True))
        assert linear_eccentricity(symbolic_circle) == 0

    def test_symbolic_imaginary_circle(self):
        center = symbols("x y", real=True)
        imaginary_radius = Symbol("r", real=True) * I
        imaginary_circle = circle(center, r=imaginary_radius)
        assert linear_eccentricity(imaginary_circle) == 0

    def test_symbolic_central_conic_standard_form(self):
        fx, r = symbols("fx r", real=True, nonzero=True)
        conic = conic_from_foci_and_radius((-fx, 0), (fx, 0), r)

        def simplified_lin_ecc(
            conic: MatrixBase, assumptions: AppliedPredicate
        ) -> Expr:
            return (
                linear_eccentricity(conic)
                .factor(deep=True)
                .refine(assumptions)
                .cancel(r - fx)
            )

        # ellipse
        assert simplified_lin_ecc(conic, Q.positive(fx) & Q.positive(r - fx)) == fx
        assert simplified_lin_ecc(-2 * conic, Q.positive(fx) & Q.positive(r - fx)) == fx
        assert simplified_lin_ecc(conic, Q.negative(fx) & Q.positive(r + fx)) == -fx

        # hyperbola
        assert simplified_lin_ecc(conic, Q.positive(r) & Q.positive(fx - r)) == fx
        assert simplified_lin_ecc(-2 * conic, Q.positive(r) & Q.positive(fx - r)) == fx
        assert simplified_lin_ecc(conic, Q.negative(fx) & Q.positive(r + fx)) == -fx

    def test_numeric_ellipse(self):
        ellipse = conic_from_foci_and_radius((1, 2), (4, 6), 5)
        assert linear_eccentricity(ellipse) == Rational(5, 2)

    def test_numeric_hyperbola(self):
        hyperbola = conic_from_foci_and_radius((1, 2), (4, 6), 2)
        assert linear_eccentricity(hyperbola) == Rational(5, 2)

    def test_symbolic_parabola(self):
        focus = (0, 0)
        directrix = Matrix(symbols("a:c", positive=True))
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        assert linear_eccentricity(parabola).is_infinite

    def test_imaginary_ellipse(self):
        imaginary_ellipse = ellipse((1, 2), 4 * I, 5 * I)
        assert linear_eccentricity(imaginary_ellipse) == 3

    def test_parallel_lines(self):
        c1, c2 = symbols("c1 c2", real=True)
        line1 = Matrix([1, 2, c1])
        line2 = Matrix([1, 2, c2])
        line_pair = line_pair_conic(line1, line2)
        assert linear_eccentricity(line_pair) == nan

    def test_crossing_lines(self):
        assert linear_eccentricity(CROSSING_LINES) == 0

    @pytest.mark.parametrize("conic", sample_conics(central=True))
    def test_from_radii(self, conic: Conic):
        le = sqrt(primary_radius(conic) ** 2 - secondary_radius(conic) ** 2)
        assert linear_eccentricity(conic).equals(le)

    @pytest.mark.parametrize("conic", sample_conics())
    def test_from_eccentricity(self, conic: Conic):
        le = primary_radius(conic) * eccentricity(conic)
        assert linear_eccentricity(conic).equals(le)

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_focal_parameter(self, conic: Conic):
        le = secondary_radius(conic) ** 2 / focal_parameter(conic)
        assert linear_eccentricity(conic).equals(le)

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_focal_length(self, conic: Conic):
        le = primary_radius(conic) - focal_length(conic)
        assert linear_eccentricity(conic).equals(le)

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_center_directrix_distance(self, conic: Conic):
        le = primary_radius(conic) ** 2 / center_directrix_distance(conic)
        assert linear_eccentricity(conic).equals(le)

    def test_from_center_directrix_distance_and_focal_parameter(self):
        def le(conic: Conic) -> Expr:
            return center_directrix_distance(conic) - focal_parameter(conic)

        assert linear_eccentricity(ELLIPSE).equals(le(ELLIPSE))
        assert linear_eccentricity(HYPERBOLA).equals(le(HYPERBOLA))
        assert linear_eccentricity(IMAGINARY_ELLIPSE).equals(le(IMAGINARY_ELLIPSE))


class TestCenterDirectrixDistance:
    def test_symbolic_ellipse(self):
        lin_ecc, f_len = symbols("l f", positive=True)
        radius = lin_ecc + f_len
        conic = conic_from_foci_and_radius((-lin_ecc, 0), (lin_ecc, 0), radius)
        assert is_ellipse(conic, simplifier=factor) is True
        # factor() resolves a square root and the sign in a Piecewise
        cd = center_directrix_distance(conic).factor()
        assert cd.equals(radius**2 / lin_ecc)

    def test_symbolic_hyperbola(self):
        radius = Symbol("r", positive=True)
        f_len = Symbol("f", negative=True)
        lin_ecc = radius - f_len
        conic = conic_from_foci_and_radius((-lin_ecc, 0), (lin_ecc, 0), radius)
        assert is_hyperbola(conic) is True
        cd = center_directrix_distance(conic).factor()  # resolves √((2·r - f)²)
        assert cd.equals(radius**2 / lin_ecc)

    def test_ellipse_from_focus_and_directrix(self):
        directrix_x = Rational(25, 3)
        directrix = vertical_line(directrix_x)
        conic = conic_from_focus_and_directrix((3, 0), directrix, Rational(3, 5))
        assert conic_center(conic) == Matrix([0, 0])
        assert center_directrix_distance(conic) == directrix_x

    @pytest.mark.parametrize("conic", sample_conics(degenerate=False))
    def test_matrix_scale_does_not_matter(self, conic: Conic):
        cd = center_directrix_distance(conic)
        assert center_directrix_distance(-3 * conic).equals(cd)

    def test_circle(self):
        # The directrix is the ideal line
        assert center_directrix_distance(CIRCLE) == zoo
        assert center_directrix_distance(IMAGINARY_UNIT_CIRCLE) == zoo

    def test_parabola(self):
        # The center is an ideal point
        assert center_directrix_distance(PARABOLA) == zoo

    def test_degenerate_conic(self):
        assert center_directrix_distance(FINITE_POINT_CONIC) == 0
        assert center_directrix_distance(CROSSING_LINES) == 0
        assert center_directrix_distance(ZERO_RADIUS_CIRCLE) == nan
        assert center_directrix_distance(PARALLEL_LINES) == nan

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_linear_eccentricity(self, conic: Conic):
        cd = primary_radius(conic) ** 2 / linear_eccentricity(conic)
        assert center_directrix_distance(conic).equals(cd)

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_eccentricity(self, conic: Conic):
        cd = primary_radius(conic) / eccentricity(conic)
        assert center_directrix_distance(conic).equals(cd)

    @pytest.mark.parametrize("conic", sample_conics(central=True, degenerate=False))
    def test_from_focal_parameter(self, conic: Conic):
        cd = linear_eccentricity(conic) + focal_parameter(conic)
        assert center_directrix_distance(conic).equals(cd)


class TestCenterToFocusVector:
    def test_ellipse(self):
        ellipse = conic_from_foci_and_radius((2, 3), (5, 8), 13)
        expected_vec = Matrix([Rational(3, 2), Rational(5, 2)])
        assert center_to_focus_vector(ellipse) == expected_vec
        assert center_to_focus_vector(-ellipse) == expected_vec

    def test_hyperbola(self):
        hyperbola = conic_from_foci_and_radius((13, 8), (5, 3), 2)
        expected_vec = Matrix([4, Rational(5, 2)])
        assert center_to_focus_vector(hyperbola) == expected_vec
        assert center_to_focus_vector(-hyperbola) == expected_vec

    def test_imaginary_ellipse(self):
        im_ellipse = conic_from_foci_and_radius((2, 3), (5, 8), 13 * I)
        expected_vec = Matrix([Rational(3, 2), Rational(5, 2)])
        assert center_to_focus_vector(im_ellipse) == expected_vec

    def test_imaginary_circle(self):
        assert center_to_focus_vector(IMAGINARY_UNIT_CIRCLE) == Matrix([0, 0])

    def test_parabola(self):
        parabola = conic_from_poly(x * x - y)
        assert center_to_focus_vector(parabola) == Matrix([nan, zoo])
        assert center_to_focus_vector(-parabola) == Matrix([nan, zoo])

    def test_finite_point_conic(self):
        assert center_to_focus_vector(FINITE_POINT_CONIC) == Matrix([0, 0])

    def test_ideal_point_conic(self):
        assert center_to_focus_vector(point_conic([2, 1, 0])) == Matrix([nan, nan])

    def test_crossing_lines(self):
        assert center_to_focus_vector(CROSSING_LINES) == Matrix([0, 0])

    @pytest.mark.parametrize("conic", [ELLIPSE, HYPERBOLA, -HYPERBOLA])
    def test_points_toward_first_vertex(self, conic: Conic):
        cfv = center_to_focus_vector(conic)
        assert is_positive_multiple(cfv, center_to_vertex_vector(conic))


class TestCentralConicFoci:
    def test_ellipse(self):
        foci = (Matrix([5, 8]), Matrix([2, 3]))
        ellipse = conic_from_foci_and_radius(*foci, 13)
        assert central_conic_foci(ellipse) == foci
        assert central_conic_foci(-ellipse) == foci

    def test_hyperbola(self):
        foci = (Matrix([13, 8]), Matrix([5, 3]))
        hyperbola = conic_from_foci_and_radius(*foci, 2)
        assert central_conic_foci(hyperbola) == foci
        assert central_conic_foci(-hyperbola) == foci

    def test_parabola(self):
        assert central_conic_foci(PARABOLA) == tuple([Matrix([nan, nan])] * 2)

    def test_finite_point_conic(self):
        point = point_conic([1, 2])
        assert central_conic_foci(point) == tuple([Matrix([1, 2])] * 2)

        zero_circle = circle((1, 2), r=0)
        assert central_conic_foci(zero_circle) == tuple([Matrix([1, 2])] * 2)

    def test_ideal_point_conic(self):
        ideal_point = point_conic([2, 1, 0])
        assert central_conic_foci(ideal_point) == tuple([Matrix([nan, nan])] * 2)

    def test_crossing_lines(self):
        line1 = Matrix([1, 2, 3])
        line2 = Matrix([4, 5, 6])
        line_pair = line_pair_conic(line1, line2)
        assert central_conic_foci(line_pair) == tuple([Matrix([1, -2])] * 2)


class TestCentralConicDirectrices:
    @pytest.mark.parametrize(
        ("focus1", "focus2", "radius", "scale"),
        [
            ((1, 2), (4, 6), 5, 1),  # ellipse, positive slope
            ((1, 2), (4, 6), 2, -2),  # hyperbola, positive slope
            ((1, 2), (4, 6), 2 * I, -2),  # imaginary ellipse, positive slope
            ((1, 2), (4, -2), 5, -2),  # ellipse, negative slope
            ((-3, 2), (5, 2), 5, 1),  # horizontal ellipse
            ((1, -2), (1, 6), 5, -2),  # vertical ellipse
        ],
    )
    def test_directrix_of_each_focus(
        self,
        focus1: tuple[int, int],
        focus2: tuple[int, int],
        radius: Complex,
        scale: int,
    ):
        """The signed distances of each directrix from the center and its focus
        are the center-directrix distance and the focal parameter.
        """
        conic = conic_from_foci_and_radius(focus1, focus2, radius) * scale
        center = conic_center(conic)
        foci = central_conic_foci(conic)
        directrices = central_conic_directrices(conic)
        for focus, directrix in zip(foci, directrices, strict=True):
            center_distance = point_line_distance(center, directrix)
            focus_distance = point_line_distance(focus, directrix)
            assert center_distance == center_directrix_distance(conic)
            assert focus_distance == focal_parameter(conic)

    @pytest.mark.parametrize("conic", sample_conics(central=True))
    def test_distances_for_all_central_conics(self, conic: Conic):
        """The distance identities hold for circles (`zoo`), point conics and
        crossing lines (0), and the zero-radius circle (`nan`) too.
        """
        center = conic_center(conic)
        foci = central_conic_foci(conic)
        directrices = central_conic_directrices(conic)
        for focus, directrix in zip(foci, directrices, strict=True):
            center_distance = point_line_distance(center, directrix)
            focus_distance = point_line_distance(focus, directrix)
            # equals() proves unsimplified radical expressions zero
            assert center_distance.equals(center_directrix_distance(conic))
            assert focus_distance.equals(focal_parameter(conic))

    @pytest.mark.parametrize("conic", [ELLIPSE, HYPERBOLA, IMAGINARY_ELLIPSE])
    def test_normals_point_from_focus_to_center(self, conic: Conic):
        center = conic_center(conic)
        foci = central_conic_foci(conic)
        directrices = central_conic_directrices(conic)
        for focus, directrix in zip(foci, directrices, strict=True):
            focus_to_center = ideal_point(*(center - focus).flat())
            assert is_positive_multiple(line_normal(directrix), focus_to_center)

    @pytest.mark.parametrize(
        "conic",
        [ELLIPSE, HYPERBOLA, IMAGINARY_ELLIPSE, CIRCLE, IMAGINARY_CIRCLE],
    )
    def test_polars_of_foci(self, conic: Conic):
        focus1, focus2 = central_conic_foci(conic)
        directrix1, directrix2 = central_conic_directrices(conic)
        assert is_nonzero_multiple(directrix1, polar_line(conic, focus1))
        assert is_nonzero_multiple(directrix2, polar_line(conic, focus2))

    def test_symbolic_center(self):
        cx, cy = symbols("cx cy", real=True)
        r1, r2 = 5, 3
        c = sqrt(r1**2 - r2**2)
        directrix1, directrix2 = central_conic_directrices(ellipse((cx, cy), r1, r2))
        assert is_nonzero_multiple(directrix1, vertical_line(cx + r1**2 / c))
        assert is_nonzero_multiple(directrix2, vertical_line(cx - r1**2 / c))

    def test_imaginary_ellipse_directrices_are_real(self):
        directrix1, directrix2 = central_conic_directrices(IMAGINARY_ELLIPSE)
        assert is_real_matrix(directrix1) is True
        assert is_real_matrix(directrix2) is True

    @pytest.mark.parametrize("conic", [CIRCLE, IMAGINARY_CIRCLE])
    def test_circles(self, conic: Conic):
        directrix1, directrix2 = central_conic_directrices(conic)
        assert is_nonzero_multiple(directrix1, IDEAL_LINE)
        assert is_nonzero_multiple(directrix2, IDEAL_LINE)

    def test_zero_radius_circle(self):
        directrices = central_conic_directrices(ZERO_RADIUS_CIRCLE)
        assert directrices == (ZERO_LINE, ZERO_LINE)

    def test_finite_point_conic(self):
        center = (1, 2)
        angle = pi / 6
        point = shrink_conic_to_zero(ellipse(center, 5, 3, r1_angle=angle))
        conjugate_axis = line_through_point(center, normal=(cos(angle), sin(angle)))
        directrix1, directrix2 = central_conic_directrices(point)
        assert is_nonzero_multiple(directrix1, conjugate_axis)
        assert is_nonzero_multiple(directrix2, conjugate_axis)

    def test_crossing_lines(self):
        line_pair = conic_from_poly(x * x - y * y)
        directrix1, directrix2 = central_conic_directrices(line_pair)
        assert is_nonzero_multiple(directrix1, Y_AXIS)
        assert is_nonzero_multiple(directrix2, Y_AXIS)

        directrix1, directrix2 = central_conic_directrices(-line_pair)
        assert is_nonzero_multiple(directrix1, X_AXIS)
        assert is_nonzero_multiple(directrix2, X_AXIS)

    def test_ellipse_on_positive_side(self):
        center = conic_center(ELLIPSE)
        covertex_offset = center_to_covertex_vector(ELLIPSE)
        points = [
            *central_conic_vertices(ELLIPSE),
            center + covertex_offset,
            center - covertex_offset,
        ]
        directrix1, directrix2 = central_conic_directrices(ELLIPSE)
        for point in points:
            assert point_line_distance(point, directrix1).is_positive
            assert point_line_distance(point, directrix2).is_positive

    def test_hyperbola_branches(self):
        vertex1, vertex2 = central_conic_vertices(HYPERBOLA)
        directrix1, directrix2 = central_conic_directrices(HYPERBOLA)
        assert point_line_distance(vertex1, directrix1).is_negative
        assert point_line_distance(vertex2, directrix1).is_positive
        assert point_line_distance(vertex2, directrix2).is_negative
        assert point_line_distance(vertex1, directrix2).is_positive

    @pytest.mark.parametrize("conic", sample_conics(central=False))
    def test_non_central_conic(self, conic: Conic):
        assert central_conic_directrices(conic) == (ZERO_LINE, ZERO_LINE)


class TestVertices:
    def test_ellipse(self):
        ellipse = conic_from_foci_and_radius((0, 0), (3, 4), 10)

        assert center_to_vertex_vector(ellipse) == Matrix([6, 8])
        assert center_to_vertex_vector(-ellipse) == Matrix([6, 8])

        assert central_conic_vertices(ellipse) == (
            Matrix([Rational(15, 2), 10]),
            Matrix([Rational(-9, 2), -6]),
        )

    def test_imaginary_ellipse(self):
        im_ellipse = conic_from_foci_and_radius((0, 0), (3, 4), 10 * I)
        assert center_to_vertex_vector(im_ellipse) == Matrix([6 * I, 8 * I])
        assert center_to_vertex_vector(-im_ellipse) == Matrix([6 * I, 8 * I])

        assert central_conic_vertices(im_ellipse) == (
            Matrix([Rational(3, 2) + 6 * I, 2 + 8 * I]),
            Matrix([Rational(3, 2) - 6 * I, 2 - 8 * I]),
        )

    def test_hyperbola(self):
        hyperbola = conic_from_foci_and_radius((0, 0), (9, 12), 5)
        expected_vec = Matrix([3, 4])
        assert center_to_vertex_vector(hyperbola) == expected_vec
        assert center_to_vertex_vector(-hyperbola) == expected_vec

    def test_parabola(self):
        parabola = conic_from_poly(x * x - y)
        assert center_to_vertex_vector(parabola) == Matrix([nan, zoo])
        assert center_to_vertex_vector(-parabola) == Matrix([nan, zoo])

        nan_vector = Matrix([nan, nan])
        assert central_conic_vertices(parabola) == (nan_vector, nan_vector)

    def test_circle(self):
        assert center_to_vertex_vector(CIRCLE) == Matrix([nan, nan])
        assert center_to_vertex_vector(IMAGINARY_UNIT_CIRCLE) == Matrix([nan, nan])

        assert central_conic_vertices(CIRCLE) == (
            Matrix([nan, nan]),
            Matrix([nan, nan]),
        )

    def test_finite_point_conic(self):
        assert center_to_vertex_vector(FINITE_POINT_CONIC) == Matrix([0, 0])
        center = conic_center(FINITE_POINT_CONIC)
        assert central_conic_vertices(FINITE_POINT_CONIC) == (center, center)

    def test_zero_radius_circle(self):
        nan_vector = Matrix([nan, nan])
        assert center_to_vertex_vector(ZERO_RADIUS_CIRCLE) == nan_vector
        assert central_conic_vertices(ZERO_RADIUS_CIRCLE) == (nan_vector, nan_vector)

    def test_ideal_point_conic(self):
        conic = point_conic([2, 1, 0])
        nan_vector = Matrix([nan, nan])
        assert center_to_vertex_vector(conic) == nan_vector
        assert central_conic_vertices(conic) == (nan_vector, nan_vector)

    def test_crossing_lines(self):
        assert center_to_vertex_vector(CROSSING_LINES) == Matrix([0, 0])
        center = conic_center(CROSSING_LINES)
        assert central_conic_vertices(CROSSING_LINES) == (center, center)

    def test_other_degenerate_conics(self):
        nan_vector = Matrix([nan, nan])
        conics = [
            conic_from_poly(y * y - 1),
            conic_from_poly(y * y + 1),
            DOUBLE_FINITE_LINE,
            line_pair_conic(X_AXIS, IDEAL_LINE),
            ZERO_CONIC,
        ]
        for conic in conics:
            assert center_to_vertex_vector(conic) == nan_vector
            assert central_conic_vertices(conic) == (nan_vector, nan_vector)


class TestCovertices:
    def test_ellipse(self):
        h_ellipse = ellipse((5, 4), 3, 2, r1_direction=(1, 0))
        assert center_to_covertex_vector(h_ellipse) == Matrix([0, 2])
        assert central_conic_covertices(h_ellipse) == (Matrix([5, 6]), Matrix([5, 2]))

        v_ellipse = ellipse((5, 4), 3, 2, r1_direction=(0, 1))
        assert center_to_covertex_vector(v_ellipse) == Matrix([-2, 0])

    def test_hyperbola(self):
        assert center_to_covertex_vector(UNIT_HYPERBOLA) == Matrix([0, I])
        assert center_to_covertex_vector(conic_from_poly(x * y - 1)) == Matrix([-I, I])
        assert central_conic_covertices(UNIT_HYPERBOLA) == (
            Matrix([0, I]),
            Matrix([0, -I]),
        )

    def test_circle(self):
        assert center_to_covertex_vector(CIRCLE) == Matrix([nan, nan])
        assert center_to_covertex_vector(IMAGINARY_UNIT_CIRCLE) == Matrix([nan, nan])
        nan_vector = Matrix([nan, nan])
        assert central_conic_covertices(CIRCLE) == (nan_vector, nan_vector)

    def test_crossing_lines(self):
        assert center_to_covertex_vector(CROSSING_LINES) == Matrix([0, 0])
        center = conic_center(CROSSING_LINES)
        assert central_conic_covertices(CROSSING_LINES) == (center, center)

    def test_finite_point_conic(self):
        assert center_to_covertex_vector(FINITE_POINT_CONIC) == Matrix([0, 0])
        center = conic_center(FINITE_POINT_CONIC)
        assert central_conic_covertices(FINITE_POINT_CONIC) == (center, center)

    def test_zero_radius_circle(self):
        nan_vector = Matrix([nan, nan])
        assert center_to_covertex_vector(ZERO_RADIUS_CIRCLE) == nan_vector
        assert central_conic_covertices(ZERO_RADIUS_CIRCLE) == (nan_vector, nan_vector)

    def test_parabola(self):
        parabola = conic_from_poly(x * x - y)
        assert center_to_covertex_vector(parabola) == Matrix([zoo, nan])
        nan_vector = Matrix([nan, nan])
        assert central_conic_covertices(parabola) == (nan_vector, nan_vector)

    def test_ideal_point_conic(self):
        conic = point_conic([2, 1, 0])
        nan_vector = Matrix([nan, nan])
        assert center_to_covertex_vector(conic) == nan_vector
        assert central_conic_covertices(conic) == (nan_vector, nan_vector)

    def test_other_degenerate_conics(self):
        conics = [
            conic_from_poly(y * y - 1),
            conic_from_poly(y * y + 1),
            DOUBLE_FINITE_LINE,
            line_pair_conic(X_AXIS, IDEAL_LINE),
            ZERO_CONIC,
        ]
        nan_vector = Matrix([nan, nan])
        for conic in conics:
            assert center_to_covertex_vector(conic) == nan_vector
            assert central_conic_covertices(conic) == (nan_vector, nan_vector)


class TestShrinkToZero:
    def test_hyperbola(self):
        shrunk = shrink_conic_to_zero(HYPERBOLA)
        assert shrunk.det() == 0
        assert conic_center(HYPERBOLA) == conic_center(shrunk)
        assert are_projective_sets_equal(ideal_points(HYPERBOLA), ideal_points(shrunk))

    def test_circle(self):
        center = symbols("x y", real=True)
        symbolic_circle = circle(center, r=Symbol("r"))
        shrunk_circle = shrink_conic_to_zero(symbolic_circle)
        assert is_point_conic(shrunk_circle)
        assert conic_center(shrunk_circle) == Matrix(center)

    def test_ellipse(self):
        shrunk = shrink_conic_to_zero(ELLIPSE)
        assert is_point_conic(shrunk)
        assert conic_center(ELLIPSE) == conic_center(shrunk)
