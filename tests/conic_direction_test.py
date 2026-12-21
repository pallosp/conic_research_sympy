from typing import TYPE_CHECKING

import pytest
from sympy import (
    Abs,
    Function,
    I,
    Integral,
    Matrix,
    MatrixBase,
    S,
    Symbol,
    factor,
    pi,
    sign,
    solve,
    sqrt,
    symbols,
)
from sympy.abc import x, y

from lib.central_conic import conic_from_foci_and_radius, shrink_conic_to_zero
from lib.circle import UNIT_CIRCLE, circle
from lib.conic import conic_from_focus_and_directrix, conic_from_poly
from lib.conic_classes import is_circular
from lib.conic_direction import (
    ConicNormFactor,
    conjugate_axis_direction,
    conjugate_eigenvalue,
    focal_axis_direction,
    focal_eigenvalue,
    hyperbola_sign,
)
from lib.degenerate_conic import (
    DOUBLE_IDEAL_LINE,
    ZERO_CONIC,
    line_pair_conic,
    point_conic,
)
from lib.ellipse import ellipse
from lib.incidence import conic_contains_line
from lib.line import IDEAL_LINE, X_AXIS, Y_AXIS, angle_bisector
from lib.matrix import (
    conic_matrix,
    is_nonzero_multiple,
    is_positive_multiple,
    quadratic_form,
)
from lib.point import ORIGIN, ZERO_POINT, ideal_point_on_line
from lib.transform import rotate, transform_conic, translate
from tests.sample_conics import (
    CIRCLE,
    CROSSING_LINES,
    DOUBLE_FINITE_LINE,
    ELLIPSE,
    FINITE_POINT_CONIC,
    HYPERBOLA,
    IDEAL_POINT_CONIC,
    IMAGINARY_ELLIPSE,
    LINE_AND_IDEAL_LINE,
    PARABOLA,
    PARALLEL_LINES,
    ZERO_RADIUS_CIRCLE,
    sample_conics,
)
from tests.utils import are_projective_sets_equal

if TYPE_CHECKING:
    from lib.type_aliases import Conic


class TestConicNormFactor:
    def test_parabola_with_focus_at_origin(self):
        focus = ORIGIN
        directrix = Matrix(symbols("a:c", positive=True))
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        assert ConicNormFactor(parabola) == 1
        assert ConicNormFactor(-parabola) == -1

    def test_general_parabola(self):
        focus = ORIGIN
        directrix = Matrix(symbols("a:c", positive=True))
        parabola = conic_from_focus_and_directrix(focus, directrix, 1)
        translation = translate(symbols("dx dy", real=True))
        parabola = transform_conic(parabola, translation)
        assert ConicNormFactor(parabola) == 1

    def test_symbolic_circle(self):
        center = [*symbols("x y"), 1]
        symbolic_circle = circle(center, r=Symbol("r", positive=True))
        assert quadratic_form(symbolic_circle, Matrix(center)).factor().is_positive
        assert ConicNormFactor(symbolic_circle) == 1
        assert ConicNormFactor(-symbolic_circle) == -1

    def test_zero_radius_circle(self):
        center = symbols("x y", real=True)
        zero_circle = circle(center, r=0)
        assert quadratic_form(zero_circle, ORIGIN).is_nonpositive
        assert ConicNormFactor(zero_circle) == 1
        assert ConicNormFactor(-zero_circle) == -1

    def test_point_conic(self):
        point = symbols("x:z", positive=True)
        conic = point_conic(point)
        assert quadratic_form(conic, ORIGIN).is_nonpositive
        assert ConicNormFactor(conic) == 1
        assert ConicNormFactor(-conic, simplifier=factor) == -1

    def test_crossing_lines(self):
        b, d = symbols("b d", positive=True)
        c, e, f = symbols("c e f", real=True)
        horizontal = Matrix([0, b, c])
        non_horizontal = Matrix([d, e, f])
        line_pair = line_pair_conic(horizontal, non_horizontal)
        assert ConicNormFactor(line_pair) == 1
        assert ConicNormFactor(-line_pair) == 1

    def test_parallel_lines(self):
        a = Symbol("a", nonzero=True)
        b, c, f = symbols("b c f", real=True)
        line_pair = line_pair_conic(Matrix([a, b, c]), Matrix([a, b, f]))
        assert ConicNormFactor(line_pair) == -1
        assert ConicNormFactor(-line_pair) == 1

    def test_double_line(self):
        line = Matrix([Symbol("a", positive=True), *symbols("b c", real=True)])
        double_line = line_pair_conic(line, line)
        assert ConicNormFactor(double_line) == -1
        assert ConicNormFactor(-double_line) == 1

    def test_point_conic_with_possibly_zero_coordinates(self):
        conic = point_conic(symbols("x:z", real=True))
        assert ConicNormFactor(conic) == 1

    def test_circle_with_possibly_zero_radius(self):
        center = symbols("x y", real=True)
        conic = circle(center, r=Symbol("r", real=True))
        assert ConicNormFactor(conic) == 1
        assert ConicNormFactor(-conic) == -1

    def test_conic_containing_ideal_line(self):
        line = Matrix([Symbol("a", nonzero=True), *symbols("b c", real=True)])
        assert ConicNormFactor(line_pair_conic(line, IDEAL_LINE)) == 1
        assert ConicNormFactor(-line_pair_conic(line, IDEAL_LINE)) == 1

    def test_possibly_double_ideal_line(self):
        line = Matrix(symbols("a:c", real=True))
        conic = line_pair_conic(line, IDEAL_LINE)
        assert isinstance(ConicNormFactor(conic), ConicNormFactor)

    def test_double_ideal_line(self):
        f = Symbol("f", positive=True)
        conic = Matrix.diag(0, 0, f)
        assert ConicNormFactor(conic) == -1
        assert ConicNormFactor(-conic) == 1

    def test_zero_conic_matrix(self):
        conic = ZERO_CONIC
        assert ConicNormFactor(conic) == 1

    def test_undecidable(self):
        conic = conic_matrix(*symbols("a:f", real=True))
        assert isinstance(ConicNormFactor(conic), ConicNormFactor)

    def test_solve_does_not_crash(self):
        # solve() replaces the matrix with a scalar Dummy (subclass of Symbol),
        # and calls ConicNormFactor with it.
        k = Symbol("k", real=True)
        factor = ConicNormFactor(Matrix.diag(1, 1, k))
        # The factor is ±1, so only k - 1 can be 0.
        assert solve(factor * (k - 1), k) == [1]

    def test_function_properties(self):
        conic = conic_matrix(*symbols("a:f", real=True))
        factor = ConicNormFactor(conic)
        assert factor.is_nonzero is True
        assert factor.is_integer is True
        assert factor.is_positive is None

    def test_simplify_abs(self):
        conic = conic_matrix(*symbols("a:f", real=True))
        assert Abs(ConicNormFactor(conic)) == 1

    def test_simplify_pow(self):
        conic = conic_matrix(*symbols("a:f", real=True))
        f = ConicNormFactor(conic)
        assert f * f == 1
        assert f**3 == f
        assert 1 / f == f

    def test_simplify_nondegenerate_conic(self):
        focus = ORIGIN
        directrix = Matrix(symbols("a:c", positive=True))
        eccentricity = Symbol("e", positive=True)
        plus_minus_one = (-1) ** Symbol("n", integer=True)
        conic = conic_from_focus_and_directrix(focus, directrix, eccentricity)
        conic *= plus_minus_one
        # Ideally, ConicNormFactor(conic) should simplify to (-1)ⁿ,
        # but Sympy 1.14.0 doesn’t recognize that sign((-1)ⁿ) == (-1)ⁿ.
        assert isinstance(ConicNormFactor(conic), Function)

        f = ConicNormFactor(conic, simplifier=factor)
        assert f == sign(plus_minus_one)
        assert Abs(f) == 1

    def test_doit(self):
        f = ConicNormFactor(UNIT_CIRCLE, evaluate=False)
        assert isinstance(f, Function)
        assert f.doit() == 1

    def test_doit_deep(self):
        # The conic's elements are only evaluated by a deep doit()
        conic = Matrix.diag(1, 1, Integral(1, (Symbol("t"), 0, 1)))
        f = ConicNormFactor(conic)
        assert isinstance(f, Function)
        assert isinstance(f.doit(deep=False), Function)
        assert f.doit(deep=True) == 1
        assert f.doit() == 1

    def test_simplifier(self):
        point_conic = -shrink_conic_to_zero(
            conic_from_focus_and_directrix(
                ORIGIN,
                Matrix(symbols("a:c", positive=True)),
                S.Half,
            ),
        )
        f = ConicNormFactor(point_conic)

        # ConicNormFactor can only evaluate point_conic with a simplifier
        assert isinstance(f, Function)
        assert ConicNormFactor(point_conic, simplifier=factor) == -1

        # The simplifier can be applied later in doit()
        assert f.doit(simplifier=factor) == -1
        assert sqrt(2 * f + 3).doit(simplifier=factor) == 1


class TestHyperbolaSign:
    @pytest.mark.parametrize(
        ("conic", "expected"),
        [
            pytest.param(ELLIPSE, 1, id="ellipse"),
            pytest.param(HYPERBOLA, -1, id="hyperbola"),
            pytest.param(IMAGINARY_ELLIPSE, 1, id="imaginary ellipse"),
            pytest.param(PARABOLA, 1, id="parabola"),
            pytest.param(CIRCLE, 1, id="circle"),
            pytest.param(FINITE_POINT_CONIC, 1, id="finite point conic"),
            pytest.param(ZERO_RADIUS_CIRCLE, 1, id="zero-radius circle"),
            pytest.param(CROSSING_LINES, -1, id="crossing lines"),
            pytest.param(PARALLEL_LINES, 1, id="parallel lines"),
        ],
    )
    def test_conic_types(self, conic: Conic, expected: int):
        assert hyperbola_sign(conic) == expected
        assert hyperbola_sign(-2 * conic) == expected


class TestAxisDirection:
    def test_circle(self):
        assert focal_axis_direction(CIRCLE).is_zero_matrix
        assert conjugate_axis_direction(CIRCLE).is_zero_matrix

    def test_symbolic_circle(self):
        assert focal_axis_direction(
            circle(symbols("x y"), r=Symbol("r"))
        ).is_zero_matrix

    def test_ellipse(self):
        h_ellipse = ellipse((5, 4), 3, 2, r1_direction=(1, 0))
        assert is_positive_multiple(focal_axis_direction(h_ellipse), (1, 0, 0))
        assert is_positive_multiple(focal_axis_direction(-h_ellipse), (1, 0, 0))
        assert is_positive_multiple(conjugate_axis_direction(h_ellipse), (0, 1, 0))

        v_ellipse = ellipse((5, 4), 3, 2, r1_direction=(0, 1))
        assert is_positive_multiple(focal_axis_direction(v_ellipse), (0, 1, 0))
        assert is_positive_multiple(focal_axis_direction(-v_ellipse), (0, 1, 0))
        assert is_positive_multiple(conjugate_axis_direction(v_ellipse), (-1, 0, 0))

        rot_ellipse = ellipse((6, 5), 4, 3, r1_direction=(2, 1))
        assert is_positive_multiple(focal_axis_direction(rot_ellipse), (2, 1, 0))
        assert is_positive_multiple(focal_axis_direction(-rot_ellipse), (2, 1, 0))
        assert is_positive_multiple(conjugate_axis_direction(rot_ellipse), (-1, 2, 0))

    def test_imaginary_ellipse(self):
        focus1 = (1, 2)
        focus2 = (3, 4)
        imag_ellipse = conic_from_foci_and_radius(focus1, focus2, 5 * I)
        assert is_positive_multiple(focal_axis_direction(imag_ellipse), (1, 1, 0))
        assert is_positive_multiple(focal_axis_direction(-imag_ellipse), (1, 1, 0))

    def test_point_conic(self):
        r1_direction = (2, 1, 0)
        rotated_ellipse = ellipse((6, 5), 4, 3, r1_direction=r1_direction)
        point = shrink_conic_to_zero(rotated_ellipse)
        assert is_positive_multiple(focal_axis_direction(point), r1_direction)
        assert is_positive_multiple(focal_axis_direction(-point), r1_direction)

    def test_zero_radius_circle(self):
        assert focal_axis_direction(ZERO_RADIUS_CIRCLE) == ZERO_POINT
        assert conjugate_axis_direction(ZERO_RADIUS_CIRCLE) == ZERO_POINT

    def test_lazy_zero_radius_circle(self):
        conic = conic_matrix(*symbols("a:f"))
        direction = focal_axis_direction(conic)
        coeffs = zip(conic.flat(), ZERO_RADIUS_CIRCLE.flat(), strict=True)
        direction = direction.subs(coeffs)
        assert direction.is_zero_matrix

    def test_hyperbola(self):
        hyperbola = conic_from_poly(x * y - 1)
        assert is_positive_multiple(focal_axis_direction(hyperbola), (1, 1, 0))
        assert is_positive_multiple(focal_axis_direction(-hyperbola), (1, 1, 0))

    def test_parabola(self):
        parabola = conic_from_focus_and_directrix((1, 2), Matrix([3, 4, 5]), 1)
        assert is_positive_multiple(focal_axis_direction(parabola), (3, 4, 0))

    def test_angle_range(self):
        right_parabola = conic_from_poly(y**2 - x)
        up_parabola = conic_from_poly(x**2 - y)
        left_parabola = conic_from_poly(y**2 + x)
        down_parabola = conic_from_poly(x**2 + y)
        nw_parabola = transform_conic(up_parabola, rotate(pi / 4))
        sw_parabola = transform_conic(left_parabola, rotate(pi / 4))
        assert is_positive_multiple(focal_axis_direction(right_parabola), (1, 0, 0))
        assert is_positive_multiple(focal_axis_direction(up_parabola), (0, 1, 0))
        assert is_positive_multiple(focal_axis_direction(left_parabola), (1, 0, 0))
        assert is_positive_multiple(focal_axis_direction(down_parabola), (0, 1, 0))
        assert is_positive_multiple(focal_axis_direction(nw_parabola), (1, -1, 0))
        assert is_positive_multiple(focal_axis_direction(sw_parabola), (1, 1, 0))

    def test_line_pair(self):
        conic = line_pair_conic(X_AXIS, Y_AXIS)
        dir1 = focal_axis_direction(conic)
        dir2 = focal_axis_direction(-conic)
        assert are_projective_sets_equal([dir1, dir2], [[1, 1, 0], [1, -1, 0]])

    def test_double_line(self):
        line_pair = line_pair_conic(X_AXIS, X_AXIS)
        assert is_positive_multiple(focal_axis_direction(line_pair), (1, 0, 0))
        assert is_positive_multiple(focal_axis_direction(-line_pair), (1, 0, 0))

    def test_parallel_lines(self):
        line_pair = line_pair_conic(Matrix([1, 2, 3]), Matrix([1, 2, 4]))
        assert is_positive_multiple(focal_axis_direction(line_pair), (2, -1, 0))
        assert is_positive_multiple(focal_axis_direction(-line_pair), (2, -1, 0))

    @pytest.mark.parametrize(
        ("line1", "line2"),
        [
            (X_AXIS, Y_AXIS),
            (X_AXIS, -Y_AXIS),
            (X_AXIS, IDEAL_LINE),
            (Matrix([1, 2, 3]), Matrix([4, 5, 6])),
        ],
    )
    def test_line_pair_focal_axis_vs_angle_bisector(
        self, line1: MatrixBase, line2: MatrixBase
    ):
        line_pair = line_pair_conic(line1, line2)
        axis_dir = focal_axis_direction(line_pair)
        bisector = angle_bisector(line1, line2)
        assert is_nonzero_multiple(axis_dir, ideal_point_on_line(bisector))


class TestAxisEigenvalues:
    @pytest.mark.parametrize(
        "conic",
        [ELLIPSE, -ELLIPSE, HYPERBOLA, -HYPERBOLA, IMAGINARY_ELLIPSE, PARABOLA],
    )
    def test_focal_axis_is_eigenvector(self, conic: Conic):
        direction = focal_axis_direction(conic)[:2, 0]
        assert conic[:2, :2] * direction == focal_eigenvalue(conic) * direction

    @pytest.mark.parametrize(
        "conic",
        [ELLIPSE, -ELLIPSE, HYPERBOLA, -HYPERBOLA, IMAGINARY_ELLIPSE, PARABOLA],
    )
    def test_conjugate_axis_is_eigenvector(self, conic: Conic):
        direction = conjugate_axis_direction(conic)[:2, 0]
        product = conic[:2, :2] * direction
        assert product == direction * conjugate_eigenvalue(conic)

    @pytest.mark.parametrize(
        "conic",
        [
            ELLIPSE,
            -HYPERBOLA,
            IMAGINARY_ELLIPSE,
            PARABOLA,
            FINITE_POINT_CONIC,
            CROSSING_LINES,
            PARALLEL_LINES,
        ],
    )
    def test_focal_rayleigh_quotient(self, conic: Conic):
        direction = focal_axis_direction(conic)
        unit_direction = direction / direction.norm()
        rayleigh_quotient = quadratic_form(conic, unit_direction).simplify()
        assert rayleigh_quotient == focal_eigenvalue(conic)

    @pytest.mark.parametrize(
        "conic",
        [
            ELLIPSE,
            -HYPERBOLA,
            IMAGINARY_ELLIPSE,
            PARABOLA,
            FINITE_POINT_CONIC,
            CROSSING_LINES,
            PARALLEL_LINES,
        ],
    )
    def test_conjugate_rayleigh_quotient(self, conic: Conic):
        direction = conjugate_axis_direction(conic)
        unit_direction = direction / direction.norm()
        rayleigh_quotient = quadratic_form(conic, unit_direction).simplify()
        assert rayleigh_quotient == conjugate_eigenvalue(conic)

    @pytest.mark.parametrize("conic", [ELLIPSE, HYPERBOLA, PARABOLA, CIRCLE])
    def test_sum_is_trace(self, conic: Conic):
        eigenvalue_sum = focal_eigenvalue(conic) + conjugate_eigenvalue(conic)
        assert eigenvalue_sum == conic[:2, :2].trace()

    @pytest.mark.parametrize("conic", [ELLIPSE, HYPERBOLA, PARABOLA, CIRCLE])
    def test_product_is_determinant(self, conic: Conic):
        eigenvalue_product = focal_eigenvalue(conic) * conjugate_eigenvalue(conic)
        assert eigenvalue_product == conic[:2, :2].det()

    @pytest.mark.parametrize("scale", [1, -2])
    @pytest.mark.parametrize("conic", sample_conics())
    def test_normalized_order(self, conic: Conic, scale: int):
        scaled = conic * scale
        norm_sign = ConicNormFactor(scaled)
        focal = focal_eigenvalue(scaled) * norm_sign
        conjugate = conjugate_eigenvalue(scaled) * norm_sign
        if is_circular(conic) or conic_contains_line(conic, IDEAL_LINE):
            assert focal == conjugate
        else:
            assert focal > conjugate

    @pytest.mark.parametrize("conic", [CIRCLE, -CIRCLE])
    def test_circle(self, conic: Conic):
        assert focal_eigenvalue(conic) == conic[0, 0]
        assert conjugate_eigenvalue(conic) == conic[0, 0]

    @pytest.mark.parametrize(
        "conic",
        [
            PARABOLA,
            -PARABOLA,
            PARALLEL_LINES,
            -PARALLEL_LINES,
            DOUBLE_FINITE_LINE,
            IDEAL_POINT_CONIC,
        ],
    )
    def test_semidefinite_block(self, conic: Conic):
        assert focal_eigenvalue(conic) == 0
        assert conjugate_eigenvalue(conic) == conic[:2, :2].trace()

    @pytest.mark.parametrize("conic", [FINITE_POINT_CONIC, -FINITE_POINT_CONIC])
    def test_finite_point_conic(self, conic: Conic):
        assert abs(focal_eigenvalue(conic)) < abs(conjugate_eigenvalue(conic))

    @pytest.mark.parametrize("conic", [CROSSING_LINES, -CROSSING_LINES])
    def test_crossing_lines(self, conic: Conic):
        assert focal_eigenvalue(conic) > 0
        assert conjugate_eigenvalue(conic) < 0

    @pytest.mark.parametrize("conic", [LINE_AND_IDEAL_LINE, DOUBLE_IDEAL_LINE])
    def test_conic_containing_ideal_line(self, conic: Conic):
        assert focal_eigenvalue(conic) == 0
        assert conjugate_eigenvalue(conic) == 0
