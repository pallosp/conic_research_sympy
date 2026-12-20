from sympy import I, Matrix, Rational, Symbol, factor, pi, sqrt, symbols
from sympy.abc import x, y

from lib.central_conic import conic_from_foci_and_radius
from lib.circle import IMAGINARY_UNIT_CIRCLE, circle
from lib.conic import conic_from_focus_and_directrix, conic_from_poly
from lib.conic_classes import (
    is_central_conic,
    is_circle,
    is_circular,
    is_complex_circle,
    is_complex_double_line,
    is_complex_parabola,
    is_degenerate,
    is_double_line,
    is_ellipse,
    is_finite_conic,
    is_finite_point_conic,
    is_hyperbola,
    is_ideal_point_conic,
    is_imaginary_ellipse,
    is_line_pair,
    is_nondegenerate,
    is_parabola,
    is_point_conic,
    is_rectangular_hyperbola,
)
from lib.degenerate_conic import (
    DOUBLE_IDEAL_LINE,
    ZERO_CONIC,
    double_line_conic,
    line_pair_conic,
    point_conic,
)
from lib.ellipse import ellipse, ellipse_from_foci_and_point
from lib.hyperbola import UNIT_HYPERBOLA
from lib.line import IDEAL_LINE, X_AXIS, Y_AXIS
from lib.matrix import conic_matrix
from lib.point import ORIGIN
from tests.sample_conics import (
    CIRCLE,
    CROSSING_LINES,
    DOUBLE_FINITE_LINE,
    ELLIPSE,
    FINITE_POINT_CONIC,
    HYPERBOLA,
    IMAGINARY_ELLIPSE,
    PARABOLA,
    PARALLEL_LINES,
    ZERO_RADIUS_CIRCLE,
)


class TestIsDegenerate:
    def test_numeric(self):
        assert is_degenerate(ZERO_RADIUS_CIRCLE) is True
        assert is_degenerate(CIRCLE) is False

    def test_complex(self):
        complex_conic = Matrix.diag(1, I, 1)
        assert is_degenerate(complex_conic) is False
        assert is_nondegenerate(complex_conic) is True

    def test_general_symbolic_conic(self):
        assert is_degenerate(conic_matrix(*symbols("a:f"))) is None
        assert is_nondegenerate(conic_matrix(*symbols("a:f"))) is None

        assert is_degenerate(Matrix.diag(symbols("a c f", positive=True))) is False
        assert is_nondegenerate(Matrix.diag(symbols("a c f", positive=True))) is True

    def test_symbolic_conic_from_focus_and_directrix(self):
        focus = (0, 0)
        directrix = Matrix(symbols("a:c", positive=True))
        eccentricity = Symbol("e", positive=True)
        conic = conic_from_focus_and_directrix(focus, directrix, eccentricity)
        assert is_degenerate(conic) is False

        # focus lies on directrix
        directrix = Matrix([*symbols("a b"), 0])
        conic = conic_from_focus_and_directrix(focus, directrix, eccentricity)
        assert is_degenerate(conic) is True

    def test_symbolic_conic_from_center_and_radii(self):
        center = symbols("x y")
        r1, r2 = symbols("r1 r2", nonzero=True)
        r1_direction = symbols("dx dy", positive=True)
        conic = ellipse(center, r1, r2, r1_direction=r1_direction)
        assert is_degenerate(conic) is False

        # zero radius
        conic = ellipse(center, r1, 0, r1_direction=r1_direction)
        assert is_degenerate(conic) is True

    def test_symbolic_line_pair(self):
        line1 = Matrix(symbols("a:c"))
        line2 = Matrix(symbols("d:f"))
        line_pair = line_pair_conic(line1, line2)
        assert is_degenerate(line_pair) is True

    def test_symbolic_point_conics(self):
        zero_circle = circle(symbols("x y"), r=0)
        assert is_degenerate(zero_circle) is True

        symbolic_point_conic = point_conic(symbols("x:z"))
        assert is_degenerate(symbolic_point_conic) is True


class TestIsCentralConic:
    def test_symbolic_ellipse_from_center_and_radii(self):
        center = symbols("x y")
        symbolic_ellipse = ellipse(
            center,
            *symbols("r1 r2", positive=True),
            r1_direction=symbols("dx dy", positive=True),
        )
        assert is_central_conic(symbolic_ellipse) is True

    def test_complex_coefficients(self):
        assert is_central_conic(Matrix.diag(1, I, 1)) is True

    def test_symbolic_ellipse_from_foci_and_point(self):
        focus1 = ORIGIN
        focus2 = Matrix(symbols("fx fx", positive=True))
        point = Matrix(symbols("x y", negative=True))
        symbolic_ellipse = ellipse_from_foci_and_point(focus1, focus2, point)
        assert is_central_conic(symbolic_ellipse) is True

    def test_symbolic_parabola(self):
        directrix = Matrix(symbols("a:c", positive=True))
        parabola = conic_from_focus_and_directrix(ORIGIN, directrix, eccentricity=1)
        assert is_central_conic(parabola) is False

    def test_symbolic_hyperbola(self):
        directrix = Matrix(symbols("a:c", positive=True))
        ecc = 1 + Symbol("e", positive=True)
        hyperbola = conic_from_focus_and_directrix(ORIGIN, directrix, eccentricity=ecc)
        assert is_central_conic(hyperbola) is True

    def test_symbolic_finite_point_conic(self):
        symbolic_point_conic = point_conic(symbols("x y", real=True))
        assert is_central_conic(symbolic_point_conic) is True

    def test_symbolic_ideal_point_conic(self):
        ideal_point_conic = point_conic([*symbols("x y", real=True), 0])
        assert is_central_conic(ideal_point_conic) is False

    def test_symbolic_crossing_lines(self):
        line = Matrix(symbols("a:c", positive=True))
        line_pair = line_pair_conic(line, X_AXIS)
        assert is_central_conic(line_pair) is True

    def test_symbolic_parallel_lines(self):
        a, b = symbols("a b", positive=True)
        c1, c2 = symbols("c1 c2", real=True)
        line_pair = line_pair_conic(Matrix([a, b, c1]), Matrix([a, b, c2]))
        assert is_central_conic(line_pair) is False

    def test_symbolic_finite_plus_ideal_line(self):
        line = Matrix(symbols("a:c", positive=True))
        line_pair = line_pair_conic(line, IDEAL_LINE)
        assert is_central_conic(line_pair) is False

    def test_symbolic_general_line_pair(self):
        line1 = Matrix(symbols("a:c", positive=True))
        line2 = Matrix(symbols("d:f", positive=True))
        line_pair = line_pair_conic(line1, line2)
        assert is_central_conic(line_pair) is None


class TestIsFiniteConic:
    def test_numeric(self):
        assert is_finite_conic(CIRCLE) is True
        assert is_finite_conic(ZERO_RADIUS_CIRCLE) is True
        assert is_finite_conic(PARABOLA) is False
        assert is_finite_conic(HYPERBOLA) is False
        assert is_finite_conic(conic_from_poly(x * y - 1)) is False
        assert is_finite_conic(CROSSING_LINES) is False

    def test_complex_coefficients(self):
        assert is_finite_conic(conic_from_poly((x - I) ** 2 + y**2 - 1)) is False

    def test_symbolic_conic(self):
        assert is_finite_conic(conic_matrix(*symbols("a:f"))) is None

    def test_symbolic_circle(self):
        center = symbols("x y", real=True)
        radius = Symbol("r", positive=True)
        symbolic_circle = circle(center, r=radius)
        assert is_finite_conic(symbolic_circle) is True

    def test_symbolic_imaginary_ellipse(self):
        imaginary_ellipse = Matrix.diag(symbols("a c f", positive=True))
        assert is_finite_conic(imaginary_ellipse) is True

    def test_symbolic_point_conics(self):
        zero_circle = circle(symbols("x y", real=True), r=0)
        assert is_finite_conic(zero_circle) is True

        finite_point_conic = point_conic(symbols("x y", real=True))
        assert is_finite_conic(finite_point_conic) is True

        ideal_point_conic = point_conic([*symbols("x y"), 0])
        assert is_finite_conic(ideal_point_conic) is False

    def test_symbolic_line_pair(self):
        line1 = Matrix(symbols("a:c", real=True))
        line2 = Matrix(symbols("d:f", real=True))
        assert is_finite_conic(line_pair_conic(line1, line2)) is False


class TestIsEllipse:
    def test_numeric(self):
        assert is_ellipse(ELLIPSE) is True
        assert is_ellipse(CIRCLE) is True
        assert is_ellipse(-CIRCLE) is True
        assert is_ellipse(HYPERBOLA) is False
        assert is_ellipse(IMAGINARY_UNIT_CIRCLE) is False
        assert is_ellipse(-IMAGINARY_UNIT_CIRCLE) is False
        assert is_ellipse(ZERO_RADIUS_CIRCLE) is False
        assert is_ellipse(FINITE_POINT_CONIC) is False

    def test_complex_coefficients(self):
        assert is_ellipse(conic_from_poly((x - I) ** 2 + y**2 - 1)) is False

    def test_undecidable(self):
        assert is_ellipse(conic_matrix(*symbols("a:f"))) is None

    def test_symbolic_ellipse(self):
        center = symbols("x y", real=True)
        assert is_ellipse(ellipse(center, *symbols("r1 r2", positive=True))) is True
        assert is_ellipse(ellipse(center, *symbols("r1 r2"))) is None

    def test_point_conic(self):
        symbolic_point_conic = point_conic(symbols("x:z"))
        assert is_ellipse(symbolic_point_conic) is False

    def test_simplifier(self):
        # The conic matrix has l² - (l + f)² = -f·(2l + f) < 0 on its diagonal
        lin_ecc, focal_length = symbols("l f", positive=True)
        radius = lin_ecc + focal_length
        conic = conic_from_foci_and_radius((-lin_ecc, 0), (lin_ecc, 0), radius)
        assert is_ellipse(conic) is None
        assert is_ellipse(conic, simplifier=factor) is True


class TestIsCircle:
    def test_symbolic_circular_conics(self):
        x, y = symbols("x y", real=True)

        symbolic_circle = circle((x, y), r=Symbol("r", positive=True))
        assert is_circle(symbolic_circle) is True

        circle_or_point = circle((x, y), r=Symbol("r", nonnegative=True))
        assert is_circle(circle_or_point) is None

        imaginary_circle = circle((x, y), r=Symbol("r", positive=True) * I)
        assert is_circle(imaginary_circle) is False

        assert is_circle(DOUBLE_IDEAL_LINE) is False

    def test_complex_coefficients(self):
        assert is_circle(conic_from_poly((x - I) ** 2 + y**2 - 1)) is False

    def test_symbolic_ellipse(self):
        x, y = symbols("x y", real=True)
        r1, r2 = symbols("r1 r2", positive=True)

        assert is_circle(ellipse((x, y), r1, r1)) is True
        assert is_circle(ellipse((x, y), r1, r2)) is None
        assert is_circle(ellipse((x, y), r1, r1 + r2)) is False


class TestIsComplexCircle:
    def test_numeric(self):
        assert is_complex_circle(CIRCLE) is True
        assert is_complex_circle(IMAGINARY_UNIT_CIRCLE) is True
        assert is_complex_circle(ZERO_RADIUS_CIRCLE) is False
        assert is_complex_circle(ELLIPSE) is False

    def test_complex_coefficients(self):
        conic = conic_from_poly((x - I) ** 2 + y**2 - 1)
        assert is_complex_circle(conic) is True


class TestIsImaginaryEllipse:
    def test_numeric(self):
        assert is_imaginary_ellipse(IMAGINARY_ELLIPSE) is True
        assert is_imaginary_ellipse(IMAGINARY_UNIT_CIRCLE) is True
        assert is_imaginary_ellipse(-IMAGINARY_UNIT_CIRCLE) is True
        assert is_imaginary_ellipse(ELLIPSE) is False

    def test_complex_coefficients(self):
        # The leading principal minors 1, 3, 3 are positive.
        conic = Matrix([[1, I, 0], [I, 2, 0], [0, 0, 1]])
        assert is_imaginary_ellipse(conic) is False

    def test_symbolic_ellipse(self):
        center = symbols("x y", real=True)
        r = symbols("r1 r2", positive=True)
        imag_r = [r[0] * I, r[1] * I]
        r1_dir = symbols("dx dy", positive=True)
        assert is_imaginary_ellipse(ellipse(center, *r)) is False
        assert is_imaginary_ellipse(ellipse(center, *r, r1_direction=r1_dir)) is False
        assert is_imaginary_ellipse(ellipse(center, *imag_r)) is True
        assert (
            is_imaginary_ellipse(ellipse(center, *imag_r, r1_direction=r1_dir)) is True
        )

    def test_symbolic_ellipse_from_focus_and_directrix(self):
        focus = ORIGIN
        directrix = Matrix(symbols("a:c", positive=True))
        eccentricity = Symbol("e", positive=True) * I
        conic = conic_from_focus_and_directrix(focus, directrix, eccentricity)
        assert is_imaginary_ellipse(conic)

    def test_simplifier(self):
        # The conic matrix has l² - (l + f)² = -f·(2l + f) < 0 on its diagonal
        lin_ecc, focal_length = symbols("l f", positive=True)
        radius = lin_ecc + focal_length
        conic = conic_from_foci_and_radius((-lin_ecc, 0), (lin_ecc, 0), radius)
        assert is_imaginary_ellipse(conic) is None
        assert is_imaginary_ellipse(conic, simplifier=factor) is False

    def test_symbolic_point_conics(self):
        zero_circle = circle(symbols("x y"), r=0)
        assert is_imaginary_ellipse(zero_circle) is False

        symbolic_point_conic = point_conic(symbols("x:z"))
        assert is_imaginary_ellipse(symbolic_point_conic) is False


class TestIsParabola:
    def test_numeric(self):
        assert is_parabola(PARABOLA) is True
        assert is_parabola(conic_from_poly(x * x - y)) is True
        assert is_parabola(PARALLEL_LINES) is False
        assert is_parabola(CIRCLE) is False

    def test_complex_coefficients(self):
        assert is_parabola(conic_from_poly((x - I) ** 2 - y)) is False

    def test_symbolic(self):
        assert is_parabola(conic_matrix(*symbols("a:f"))) is None

    def test_symbolic_focus_and_directrix(self):
        focus = (0, 0)
        directrix = Matrix(symbols("a:c", positive=True))
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        assert is_parabola(parabola) is True

    def test_symbolic_point_conics(self):
        zero_circle = circle(symbols("x y"), r=0)
        assert is_parabola(zero_circle) is False

        symbolic_point_conic = point_conic(symbols("x:z"))
        assert is_parabola(symbolic_point_conic) is False


class TestIsComplexParabola:
    def test_numeric(self):
        assert is_complex_parabola(PARABOLA) is True
        assert is_complex_parabola(PARALLEL_LINES) is False
        assert is_complex_parabola(CIRCLE) is False

    def test_complex_coefficients(self):
        assert is_complex_parabola(conic_from_poly((x - I) ** 2 - y)) is True


class TestIsHyperbola:
    def test_numeric(self):
        assert is_hyperbola(HYPERBOLA) is True
        assert is_hyperbola(conic_from_poly(x * y - 1)) is True
        assert is_hyperbola(CROSSING_LINES) is False
        assert is_hyperbola(CIRCLE) is False

    def test_complex_coefficients(self):
        assert is_hyperbola(Matrix.diag(1, -1, I)) is False

    def test_unspecified(self):
        assert is_hyperbola(conic_matrix(*symbols("a:f"))) is None

    def test_symbolic_ellipse_or_parabola(self):
        focus = (0, 0)
        # Real line not going through the focus
        directrix = Matrix(symbols("a:c", positive=True))

        circle = conic_from_focus_and_directrix(focus, directrix, 0)
        assert is_hyperbola(circle) is False

        ellipse = conic_from_focus_and_directrix(focus, directrix, Rational(1, 2))
        assert is_hyperbola(ellipse) is False

        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        assert is_hyperbola(parabola) is False

    def test_symbolic_hyperbola(self):
        focus = (0, 0)
        # Real line not going through the focus
        directrix = Matrix(symbols("a:c", positive=True))
        # Eccentricity greater than 1
        eccentricity = Symbol("e", positive=True) + 1
        hyperbola = conic_from_focus_and_directrix(focus, directrix, eccentricity)
        assert is_hyperbola(hyperbola) is True

    def test_symbolic_point_conics(self):
        zero_circle = circle(symbols("x y"), r=0)
        assert is_hyperbola(zero_circle) is False

        symbolic_point_conic = point_conic(symbols("x:z"))
        assert is_hyperbola(symbolic_point_conic) is False


class TestIsCircular:
    def test_numeric(self):
        assert is_circular(CIRCLE) is True
        assert is_circular(circle((1, 2), r=I)) is True
        assert is_circular(ellipse((0, 0), 1, 1)) is True
        assert is_circular(ellipse((0, 0), 1, 1, r1_angle=pi / 4)) is True
        assert is_circular(ZERO_RADIUS_CIRCLE) is True
        assert is_circular(ELLIPSE) is False
        assert is_circular(HYPERBOLA) is False
        assert is_circular(FINITE_POINT_CONIC) is False
        assert is_circular(CROSSING_LINES) is False
        assert is_circular(double_line_conic(X_AXIS)) is False
        assert is_circular(DOUBLE_FINITE_LINE) is False
        assert is_circular(line_pair_conic(IDEAL_LINE, X_AXIS)) is False
        assert is_circular(DOUBLE_IDEAL_LINE) is False

    def test_complex_coefficients(self):
        assert is_circular(I * CIRCLE) is True
        assert is_circular(conic_from_poly((x - I) ** 2 + y**2 - 1)) is True

    def test_symbolic_ideal_point_conic(self):
        ideal_point_conic = point_conic([*symbols("x y", positive=True), 0])
        assert is_circular(ideal_point_conic) is False

    def test_symbolic_zero_radius_circle(self):
        r = Symbol("r")
        assert is_circular(circle((0, 0), r=r)) is True

    def test_symbolic_ellipse(self):
        x, y = symbols("x y", real=True)
        r1, r2 = symbols("r1 r2", positive=True)
        assert is_circular(ellipse((x, y), r1, r1)) is True
        assert is_circular(ellipse((x, y), r1, r2)) is None
        assert is_circular(ellipse((x, y), r1, r1 + r2)) is False

    def test_symbolic_conics(self):
        pos1, pos2 = symbols("pos1 pos2", positive=True)
        neg = Symbol("neg", negative=True)
        assert is_circular(conic_from_poly(pos1 * x**2 + pos1 * y**2)) is True
        assert is_circular(conic_from_poly(pos1 * x**2 + neg * y**2)) is False
        assert is_circular(conic_from_poly(pos1 * x**2 + pos2 * y**2)) is None


class TestIsLinePair:
    def test_numeric(self):
        assert is_line_pair(CROSSING_LINES) is True
        assert is_line_pair(PARALLEL_LINES) is True
        assert is_line_pair(DOUBLE_FINITE_LINE) is True
        assert is_line_pair(line_pair_conic(X_AXIS, IDEAL_LINE)) is True
        assert is_line_pair(DOUBLE_IDEAL_LINE) is True
        assert is_line_pair(conic_from_poly(x * x - y * y)) is True
        assert is_line_pair(HYPERBOLA) is False
        assert is_line_pair(conic_from_poly(x * y - 1)) is False
        assert is_line_pair(PARABOLA) is False
        assert is_line_pair(CIRCLE) is False
        assert is_line_pair(ZERO_CONIC) is False

    def test_complex_coefficients(self):
        lines = line_pair_conic(Matrix([1, I, 0]), Matrix([1, 2 * I, 0]))
        # Scaling by I makes b² - a·c, d² - a·f and e² - c·f non-negative.
        assert is_line_pair(I * lines) is False

    def test_undecidable(self):
        assert is_line_pair(conic_matrix(*symbols("a:f", positive=True))) is None

    def test_symbolic_line_pair(self):
        line_or_zero_vector = Matrix(symbols("a:c", real=True))
        line1 = Matrix(symbols("d:f", positive=True))
        line2 = Matrix(symbols("g:i", positive=True))
        assert is_line_pair(line_pair_conic(line_or_zero_vector, line1)) is None
        assert is_line_pair(line_pair_conic(line1, line1)) is True
        assert is_line_pair(line_pair_conic(line1, line2)) is True

    def test_symbolic_finite_point_conics(self):
        assert is_line_pair(circle(symbols("x y"), r=0)) is False
        assert is_line_pair(point_conic(symbols("x y", real=True))) is False

    def test_symbolic_ideal_point_conic(self):
        ideal_point_conic = point_conic([*symbols("x y", positive=True), 0])
        assert is_line_pair(ideal_point_conic) is False


class TestIsDoubleLine:
    def test_numeric(self):
        assert is_double_line(DOUBLE_FINITE_LINE) is True
        assert is_double_line(DOUBLE_IDEAL_LINE) is True
        assert is_double_line(CROSSING_LINES) is False
        assert is_double_line(PARALLEL_LINES) is False
        assert is_double_line(line_pair_conic(X_AXIS, IDEAL_LINE)) is False
        assert is_double_line(ZERO_CONIC) is False

    def test_complex_coefficients(self):
        assert is_double_line(double_line_conic(Matrix([1, I, 1]))) is False

    def test_symbolic_line_pair(self):
        line_or_zeros = Matrix(symbols("a:c", real=True))
        real_line1 = Matrix(symbols("d:f", positive=True))
        real_line2 = Matrix(symbols("g:i", positive=True))
        assert is_double_line(line_pair_conic(real_line1, real_line1)) is True
        assert is_double_line(line_pair_conic(line_or_zeros, line_or_zeros)) is None
        assert is_double_line(line_pair_conic(real_line1, real_line2)) is None
        assert is_double_line(line_pair_conic(real_line1, IDEAL_LINE)) is False

    def test_symbolic_point(self):
        assert is_double_line(circle(symbols("x y", real=True), r=0)) is False


class TestIsComplexDoubleLine:
    def test_numeric(self):
        assert is_complex_double_line(DOUBLE_FINITE_LINE) is True
        assert is_complex_double_line(DOUBLE_IDEAL_LINE) is True
        assert is_complex_double_line(CROSSING_LINES) is False
        assert is_complex_double_line(ZERO_CONIC) is False

    def test_complex_coefficients(self):
        assert is_complex_double_line(double_line_conic(Matrix([1, I, 1]))) is True


class TestIsPointConic:
    def test_numeric(self):
        assert is_point_conic(ZERO_CONIC) is False

    def test_complex_coefficients(self):
        lines = line_pair_conic(Matrix([1, I, 0]), Matrix([1, 2 * I, 0]))
        assert is_point_conic(lines) is False

    def test_zero_radius_circle(self):
        zero_circle = circle(symbols("x y", real=True), r=0)
        assert is_point_conic(zero_circle) is True
        assert is_point_conic(-zero_circle) is True

    def test_finite_point_conic(self):
        point = point_conic(symbols("x y", real=True))
        assert is_point_conic(point) is True

    def test_ideal_point_conic(self):
        point = point_conic([*symbols("x y", positive=True), 0])
        assert is_point_conic(point) is True

    def test_line_pair(self):
        line1 = Matrix(symbols("a:c", real=True))
        line2 = Matrix(symbols("d:f", real=True))
        line_pair = line_pair_conic(line1, line2)
        assert is_point_conic(line_pair) is False

    def test_circle(self):
        center = symbols("x y")
        radius = Symbol("r", positive=True)
        symbolic_circle = circle(center, r=radius)
        assert is_point_conic(symbolic_circle) is False

    def test_circle_undecidable(self):
        center = symbols("x y")
        radius = Symbol("r", nonnegative=True)
        symbolic_circle = circle(center, r=radius)
        assert is_point_conic(symbolic_circle) is None


class TestIsFinitePointConic:
    def test_zero_radius_circle(self):
        center = symbols("x y", real=True)
        assert is_finite_point_conic(circle(center, r=0)) is True

    def test_complex_coefficients(self):
        lines = line_pair_conic(Matrix([1, I, 0]), Matrix([1, 2 * I, 0]))
        assert is_finite_point_conic(lines) is False

    def test_circle(self):
        assert is_finite_point_conic(circle(symbols("x y"), r=1)) is False

    def test_finite_point_conic(self):
        x, y = symbols("x y", real=True)
        z = Symbol("z", nonzero=True)
        finite_point_conic = point_conic((x, y, z))
        assert is_finite_point_conic(finite_point_conic) is True

    def test_ideal_point_conic(self):
        ideal_point = point_conic((*symbols("x y"), 0))
        assert is_finite_point_conic(ideal_point) is False

    def test_line_pair_symbolic(self):
        line1 = Matrix(symbols("a:c", real=True))
        line2 = Matrix(symbols("d:f", real=True))
        line_pair = line_pair_conic(line1, line2)
        assert is_finite_point_conic(line_pair) is False

    def test_undecidable(self):
        assert is_finite_point_conic(point_conic(symbols("x:z"))) is None


class TestIsIdealPointConic:
    def test_numeric(self):
        assert is_ideal_point_conic(conic_from_poly(y * y + 1)) is True
        assert is_ideal_point_conic(PARALLEL_LINES) is False
        assert is_ideal_point_conic(conic_from_poly(y * y)) is False
        assert is_ideal_point_conic(CIRCLE) is False
        assert is_ideal_point_conic(FINITE_POINT_CONIC) is False
        assert is_ideal_point_conic(ZERO_CONIC) is False

    def test_complex_coefficients(self):
        lines = line_pair_conic(Matrix([0, 1, I]), Matrix([0, 1, 2 * I]))
        assert is_ideal_point_conic(lines) is False

    def test_zero_radius_circle(self):
        assert is_ideal_point_conic(circle(symbols("x y"), r=0)) is False

    def test_ideal_point_conic(self):
        x = Symbol("x", real=True)
        y = Symbol("y", real=True, nonzero=True)
        assert is_ideal_point_conic(point_conic((x, y, 0))) is True
        assert is_ideal_point_conic(point_conic((y, x, 0))) is True

    def test_complex_parallel_lines(self):
        a, b, c = symbols("a:c", positive=True)
        assert is_ideal_point_conic(conic_from_poly((a * x + b * y) ** 2 + c)) is True

    def test_line_pair_symbolic(self):
        line1 = Matrix(symbols("a:c", real=True))
        line2 = Matrix(symbols("d:f", real=True))
        line_pair = line_pair_conic(line1, line2)
        assert is_ideal_point_conic(line_pair) is False

    def test_undecidable(self):
        assert is_ideal_point_conic(point_conic(symbols("x:z"))) is None
        assert is_ideal_point_conic(point_conic((*symbols("x y"), 0))) is None


class TestIsRectangularHyperbola:
    def test_numeric(self):
        assert is_rectangular_hyperbola(UNIT_HYPERBOLA) is True
        assert is_rectangular_hyperbola(conic_from_poly(x * y - 1)) is True
        assert is_rectangular_hyperbola(conic_from_poly(x * x - 4 * y * y - 1)) is False
        assert is_rectangular_hyperbola(CIRCLE) is False
        assert is_rectangular_hyperbola(IMAGINARY_UNIT_CIRCLE) is False
        # Perpendicular asymptotes, but degenerate
        assert is_rectangular_hyperbola(line_pair_conic(X_AXIS, Y_AXIS)) is False

    def test_complex_coefficients(self):
        assert is_rectangular_hyperbola(conic_from_poly(x * y - I)) is False

    def test_eccentricity_sqrt_2(self):
        directrix = Matrix(symbols("a:c", positive=True))
        hyperbola = conic_from_focus_and_directrix(
            ORIGIN, directrix, eccentricity=sqrt(2)
        )
        assert is_rectangular_hyperbola(hyperbola) is True

    def test_undecidable(self):
        conic = conic_matrix(*symbols("a:f"))
        assert is_rectangular_hyperbola(conic) is None
