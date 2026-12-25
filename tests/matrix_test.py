import pytest
from sympy import (
    I,
    Identity,
    ImmutableMatrix,
    Matrix,
    MatrixSymbol,
    ShapeError,
    Symbol,
    Transpose,
    ZeroMatrix,
    cos,
    factor,
    nan,
    sin,
    sqrt,
    symbols,
)

from lib.matrix import (
    conic_coefficients,
    conic_matrix,
    is_definite_matrix,
    is_full_rank,
    is_nonzero_multiple,
    is_positive_multiple,
    is_real_matrix,
    outer_product_root,
    pivot_column,
    pivot_column_and_row,
    quadratic_form,
    scale_to_length,
    skew_matrix,
)
from tests.utils import is_explicit_matrix


class TestIsNonZeroMultiple:
    def test_vectors(self):
        assert is_nonzero_multiple(Matrix([2]), Matrix([3])) is True
        assert is_nonzero_multiple(Matrix([1, 2]), Matrix([-2, -4])) is True
        assert is_nonzero_multiple(Matrix([1, 2]), Matrix([2, 1])) is False

    def test_zero_vectors(self):
        assert is_nonzero_multiple(Matrix([0, 0]), Matrix([0, 0])) is True
        assert is_nonzero_multiple(Matrix([1, 2]), Matrix([0, 0])) is False
        assert is_nonzero_multiple(Matrix([0, 0]), Matrix([1, 2])) is False

    def test_zero_vs_undecidable_zero(self):
        x = Symbol("x")
        assert is_nonzero_multiple([x, 0, 0], [0, 0, 0]) is None
        assert is_nonzero_multiple([0, 0, 0], [x, 0, 0]) is None

    def test_zero_vs_zero_after_expansion(self):
        x = Symbol("x")
        zero_expr = (x + 1) ** 2 - x**2 - 2 * x - 1
        assert is_nonzero_multiple([zero_expr, 0], [0, 0]) is True
        assert is_nonzero_multiple([0, 0], [zero_expr + 1, 0]) is False

    def test_matrices(self):
        matrix_1234 = Matrix([[1, 2], [3, 4]])
        assert is_nonzero_multiple(Matrix([[1, 2]]), Matrix([[1], [2]])) is False
        assert is_nonzero_multiple(matrix_1234, Matrix([[2, 4], [6, 8]])) is True
        assert is_nonzero_multiple(matrix_1234, Matrix.zeros(2, 2)) is False
        assert is_nonzero_multiple(matrix_1234, Matrix([[1, 1], [1, 1]])) is False

    def test_lists(self):
        assert is_nonzero_multiple([1], [2, 3]) is False
        assert is_nonzero_multiple([0, 0], [0, 0]) is True
        assert is_nonzero_multiple([1, 2], [2, 4]) is True
        assert is_nonzero_multiple([1, 2], [0, 0]) is False
        assert is_nonzero_multiple([1, 2], [2, 3]) is False

    def test_matrix_vs_list(self):
        assert is_nonzero_multiple(Matrix([1, 2]), [2, 4]) is True
        assert is_nonzero_multiple([1, 2], Matrix([2, 4])) is True
        assert is_nonzero_multiple(Matrix([1, 2]).T, [2, 4]) is False
        assert is_nonzero_multiple(Matrix([1, 2]), [2, 3]) is False
        assert is_nonzero_multiple([1, 2], Matrix([2, 3])) is False

    def test_symbolic(self):
        x = Symbol("x")
        assert is_nonzero_multiple([x, 1], [-x, -1]) is True

        p = Symbol("p", positive=True)
        assert is_nonzero_multiple([1, 2], [p, p * 2]) is True
        assert is_nonzero_multiple([1, 2], [p, p]) is False

        nz = Symbol("nz", nonzero=True)
        assert is_nonzero_multiple([1, 2], [nz, nz * 2]) is True

    def test_complex(self):
        assert is_nonzero_multiple([1, I], [I, -1]) is True
        # Regression: |v1|²|v2|² - (v1·v2)² = 1·(1 + 1 + I²) - 1² = 0 falsely
        # signaled proportionality.
        assert is_nonzero_multiple([1, 0, 0], [1, 1, I]) is False

    def test_undecidable_pivot_minors(self):
        # The minors with the pivot 1 are 1 - x² and -x, the third one is -1.
        x = Symbol("x")
        assert is_nonzero_multiple([1, x, 1], [x, 1, 0]) is False

    def test_nonzero_only_after_expansion(self):
        x = Symbol("x", real=True)
        one = (x + 1) ** 2 - x**2 - 2 * x
        assert is_nonzero_multiple([1, 1], [one, one]) is True

    def test_undecidable(self):
        x = Symbol("x")
        assert is_nonzero_multiple([1, 2], [x, x * 2]) is None

    def test_matrix_expressions(self):
        assert is_nonzero_multiple(Identity(2), Matrix([[3, 0], [0, 3]])) is True
        assert is_nonzero_multiple(Identity(2), Matrix([[1, 1], [1, 1]])) is False
        assert is_nonzero_multiple(Identity(2), Matrix([1, 1])) is False
        assert is_nonzero_multiple(ZeroMatrix(2, 1), [0, 0]) is True
        assert is_nonzero_multiple(ZeroMatrix(2, 1), [1, 2]) is False
        column = Transpose(ImmutableMatrix([[1, 2, 3]]))
        assert is_nonzero_multiple(column, [2, 4, 6]) is True
        assert is_nonzero_multiple([2, 4, 6], column) is True

    def test_undecidable_matrix_expressions(self):
        v = MatrixSymbol("v", 2, 1)
        w = MatrixSymbol("w", 2, 1)
        assert is_nonzero_multiple(v, w) is None


class TestIsPositiveMultiple:
    def test_vectors(self):
        assert is_positive_multiple(Matrix([2]), Matrix([3])) is True
        assert is_positive_multiple(Matrix([1, 2]), Matrix([-2, -4])) is False
        assert is_positive_multiple(Matrix([1, 2]), Matrix([2, 1])) is False

    def test_zero_vectors(self):
        assert is_positive_multiple(Matrix([0, 0]), Matrix([0, 0])) is True
        assert is_positive_multiple(Matrix([1, 2]), Matrix([0, 0])) is False
        assert is_positive_multiple(Matrix([0, 0]), Matrix([1, 2])) is False

    def test_zero_vs_undecidable_zero(self):
        x = Symbol("x")
        assert is_positive_multiple([x, 0, 0], [0, 0, 0]) is None
        assert is_positive_multiple([0, 0, 0], [x, 0, 0]) is None

    def test_zero_vs_zero_after_expansion(self):
        x = Symbol("x")
        zero_expr = (x + 1) ** 2 - x**2 - 2 * x - 1
        assert is_positive_multiple([zero_expr, 0], [0, 0]) is True
        assert is_positive_multiple([0, 0], [zero_expr + 1, 0]) is False

    def test_matrices(self):
        matrix_1234 = Matrix([[1, 2], [3, 4]])
        assert is_positive_multiple(Matrix([[1, 2]]), Matrix([[1], [2]])) is False
        assert is_positive_multiple(matrix_1234, Matrix([[2, 4], [6, 8]])) is True
        assert is_positive_multiple(matrix_1234, Matrix.zeros(2, 2)) is False
        assert is_positive_multiple(matrix_1234, Matrix([[1, 1], [1, 1]])) is False

    def test_lists(self):
        assert is_positive_multiple([1], [2, 3]) is False
        assert is_positive_multiple([0, 0], [0, 0]) is True
        assert is_positive_multiple([1, 2], [2, 4]) is True
        assert is_positive_multiple([1, 2], [0, 0]) is False
        assert is_positive_multiple([1, 2], [2, 3]) is False

    def test_matrix_vs_list(self):
        assert is_positive_multiple(Matrix([1, 2]), [2, 4]) is True
        assert is_positive_multiple([1, 2], Matrix([2, 4])) is True
        assert is_positive_multiple(Matrix([1, 2]).T, [2, 4]) is False
        assert is_positive_multiple(Matrix([1, 2]), [2, 3]) is False
        assert is_positive_multiple([1, 2], Matrix([2, 3])) is False

    def test_matrix_expressions(self):
        v = MatrixSymbol("v", 2, 1)
        w = MatrixSymbol("w", 2, 1)
        assert is_positive_multiple(v, w) is None
        row = Transpose(ImmutableMatrix([1, 2]))
        assert is_positive_multiple(row, Matrix([[2, 4]])) is True
        assert is_positive_multiple(row, Matrix([[-2, -4]])) is False

    def test_symbolic(self):
        x = Symbol("x", real=True)
        assert is_positive_multiple([x, 1], [-x, -1]) is False

        p = Symbol("p", positive=True)
        assert is_positive_multiple([1, 2], [p, p * 2]) is True
        assert is_positive_multiple([1, 2], [p, p]) is False

    def test_undecidable_first_ratio(self):
        x = Symbol("x", real=True)
        one = sin(x) ** 2 + cos(x) ** 2  # Neither is_positive nor factor() decides
        assert is_positive_multiple([1, 1], [one, 1]) is True
        assert is_positive_multiple([1, 1], [-one, -1]) is False

    def test_pivot_only_in_second_matrix(self):
        x = Symbol("x", real=True)
        one = (x + 1) ** 2 - x**2 - 2 * x  # Not provably nonzero without expansion
        assert is_positive_multiple([one, 0], [1, 0]) is True
        assert is_positive_multiple([one, 0], [-1, 0]) is False

    def test_sign_only_after_expansion(self):
        x = Symbol("x", real=True)
        one = (x + 1) ** 2 - x**2 - 2 * x
        assert is_positive_multiple([1, 1], [one, one]) is True
        assert is_positive_multiple([1, 1], [-one, -one]) is False

    def test_sign_only_after_factoring(self):
        x = Symbol("x", positive=True)
        y = Symbol("y", real=True, nonzero=True)
        a = y * (x + 1)
        # The ratios (±2xy ± 2y) / (y(x + 1)) only cancel to ±2 when factored.
        assert is_positive_multiple([a], [2 * x * y + 2 * y]) is True
        assert is_positive_multiple([a], [-2 * x * y - 2 * y]) is False

    def test_complex(self):
        assert is_positive_multiple([1, I], [2, 2 * I]) is True
        assert is_positive_multiple([1, I], [-2, -2 * I]) is False
        assert is_positive_multiple([1, I], [I, -1]) is False
        # Regressions from the former dot product based implementation:
        # [1, I]·[2, 2I] = 2 + 2I² = 0 isn't positive, and the Lagrange identity
        # |v1|²|v2|² - (v1·v2)² = 1·(1 + 1 + I²) - 1² = 0 claimed proportionality.
        assert is_positive_multiple([1, 0, 0], [1, 1, I]) is False

    def test_undecidable(self):
        x = Symbol("x", real=True)
        assert is_positive_multiple([1, 2], [x, x * 2]) is None


class TestConicMatrix:
    def test_conic_matrix(self):
        assert conic_matrix(1, 2, 3, 4, 5, 6) == Matrix(
            [[1, 2, 4], [2, 3, 5], [4, 5, 6]],
        )

    def test_complex_elements(self):
        assert conic_matrix(1, 0, 1, 0, 0, I) == Matrix.diag(1, 1, I)

    def test_conic_coefficients(self):
        assert conic_coefficients(conic_matrix(1, 2, 3, 4, 5, 6)) == (1, 2, 3, 4, 5, 6)


class TestQuadraticForm:
    def test_quadratic_form(self):
        # https://www.wolframalpha.com/input?i={{1,2}}*{{1,2},{3,4}}*{{1},{2}}
        assert quadratic_form(Matrix([[1, 2], [3, 4]]), Matrix([1, 2])) == 27

    def test_matrix_expr_vector(self):
        v = MatrixSymbol("v", 2, 1)
        form = quadratic_form(Matrix([[1, 2], [3, 4]]), v)
        assert form.expand() == v[0, 0] ** 2 + 5 * v[0, 0] * v[1, 0] + 4 * v[1, 0] ** 2

    def test_matrix_expr_matrix(self):
        m = MatrixSymbol("M", 2, 2)
        form = quadratic_form(m, Matrix([1, 2]))
        assert form.expand() == m[0, 0] + 2 * m[0, 1] + 2 * m[1, 0] + 4 * m[1, 1]


class TestScaleToLength:
    def test_numeric(self):
        assert scale_to_length(Matrix([3, 4]), 10) == Matrix([6, 8])

    def test_negative_length(self):
        assert scale_to_length(Matrix([3, 4]), -5) == Matrix([-3, -4])

    def test_zero_length(self):
        assert scale_to_length(Matrix([3, 4]), 0) == Matrix([0, 0])

    def test_zero_vector(self):
        nan_vector = Matrix([nan, nan])
        assert scale_to_length(Matrix([0, 0]), 0) == nan_vector
        assert scale_to_length(Matrix([0, 0]), 5) == nan_vector
        assert scale_to_length(Matrix([0, 0]), Symbol("l")) == nan_vector

    def test_symbolic(self):
        vector = Matrix(symbols("x y", positive=True))
        length = Symbol("l", positive=True)
        scaled = scale_to_length(vector, length)
        assert scaled.norm().simplify() == length
        assert is_positive_multiple(scaled, vector) is True


class TestSkewMatrix:
    def test_cross_product(self):
        u, v = Matrix([1, 2, 3]), Matrix([4, 5, 6])
        assert skew_matrix(u) * v == u.cross(v)

    def test_skew_of_cross_product(self):
        a = Matrix(symbols("a:3"))
        b = Matrix(symbols("b:3"))
        assert skew_matrix(a.cross(b)) == b * a.T - a * b.T

    def test_matrix_expr(self):
        v = MatrixSymbol("v", 3, 1)
        skew = skew_matrix(v)
        assert not is_explicit_matrix(skew)
        assert skew.shape == (3, 3)
        assert skew.as_explicit() == Matrix(
            [[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]],
        )
        assert skew.subs(v, Matrix([1, 2, 3])) == skew_matrix(Matrix([1, 2, 3]))

    def test_scaled_matrix_expr(self):
        k = Symbol("k")
        v = MatrixSymbol("v", 3, 1)
        u = Matrix([1, 2, 3])
        # SymPy's stubs type MatrixExpr * Expr as Expr (fix upstream).
        skew = skew_matrix(k * v).subs(v, u)  # type: ignore[call-overload]  # pyright: ignore[reportCallIssue, reportArgumentType]
        assert skew.as_explicit() == skew_matrix(k * u)

    def test_invalid_shape(self):
        with pytest.raises(ShapeError, match="3D column vector"):
            skew_matrix(Matrix([1, 2]))
        with pytest.raises(ShapeError, match="3D column vector"):
            skew_matrix(MatrixSymbol("v", 2, 1))


class TestPivotColumn:
    def test_numeric(self):
        assert pivot_column(Matrix([[1, 2], [3, 4]])) == Matrix([1, 3])
        assert pivot_column(Matrix([[0, 1], [0, 2]])) == Matrix([1, 2])
        assert pivot_column(Matrix([[0, 1], [2, 0]])) == Matrix([1, 0])
        assert pivot_column(Matrix.zeros(3, 2)) == Matrix.zeros(3, 1)

    def test_symbolic(self):
        pos = Symbol("p", positive=True)
        assert pivot_column(Matrix.diag([0, pos])) == Matrix([0, pos])

        x = Symbol("x")
        assert pivot_column(Matrix.diag([x, 1])) == Matrix([0, 1])

        x = Symbol("x", nonnegative=True)
        assert pivot_column(Matrix([[x - x, 0], [x + 1, 0]])) == Matrix([0, x + 1])

    def test_complex(self):
        x = Symbol("x")
        assert pivot_column(Matrix([[x, I], [1, 0]])) == Matrix([I, 0])

    def test_undecidable(self):
        x = Symbol("x")
        column = pivot_column(Matrix([[x, 0, 0], [0, x, 0]]))
        assert not is_explicit_matrix(column)
        assert column.shape == (2, 1)
        assert column.T.shape == (1, 2)
        assert (Matrix([[1, 2]]) * column).shape == (1, 1)
        assert column.subs(x, 3) == Matrix([3, 0])


class TestPivotColumnAndRow:
    def test_numeric(self):
        column, row = pivot_column_and_row(Matrix([[0, 1, 2], [3, 4, 5]]))
        assert column == Matrix([1, 4])
        assert row == Matrix([0, 1, 2])
        assert pivot_column_and_row(Matrix([[0, 0], [1, 2]]))[1] == Matrix([1, 2])

    def test_zero_matrix(self):
        column, row = pivot_column_and_row(Matrix.zeros(2, 3))
        assert column == Matrix.zeros(2, 1)
        assert row == Matrix.zeros(3, 1)

    def test_symbolic(self):
        x = Symbol("x", nonnegative=True)
        assert pivot_column_and_row(Matrix([[x - x, 0], [1, 0]]))[1] == Matrix([1, 0])

    def test_complex(self):
        x = Symbol("x")
        _, row = pivot_column_and_row(Matrix([[x, 0], [0, 1 + I]]))
        assert row == Matrix([0, 1 + I])

    def test_same_pivot_as_pivot_column(self):
        x = Symbol("x")
        matrix = Matrix([[x, 0, 1], [2, 3, 4]])
        column, row = pivot_column_and_row(matrix)
        assert column == pivot_column(matrix) == Matrix([1, 4])
        assert row == Matrix([x, 0, 1])

    def test_undecidable(self):
        x = Symbol("x")
        matrix = Matrix([[x, 0, 0], [0, x, 0]])
        column, row = pivot_column_and_row(matrix)
        assert column == pivot_column(matrix)
        assert not is_explicit_matrix(row)
        assert row.shape == (3, 1)
        assert column.subs(x, 3) == Matrix([3, 0])
        assert row.subs(x, 3) == Matrix([3, 0, 0])


class TestOuterProductRoot:
    def test_real_vector(self):
        v = Matrix([2, 0, -3])
        root = outer_product_root(v * v.T)
        assert root * root.T == v * v.T

    def test_first_diagonal_element_zero(self):
        v = Matrix([0, 1, 2])
        assert outer_product_root(v * v.T) == v

    def test_imaginary_vector(self):
        v = Matrix([I, 2 * I, 0])
        root = outer_product_root(v * v.T)
        assert root * root.T == v * v.T

    def test_complex_vector(self):
        # The only non-zero diagonal element, 2i, is not real
        v = Matrix([1 + I, 0])
        root = outer_product_root(v * v.T)
        assert root.expand() == v

    def test_symbolic_vector(self):
        v = Matrix(symbols("x y", positive=True))
        assert outer_product_root(v * v.T) == v

    def test_zero_matrix(self):
        assert outer_product_root(Matrix.zeros(3, 3)) == Matrix.zeros(3, 1)

    def test_undecidable(self):
        x = Symbol("x")
        v = Matrix([x, 0])
        root = outer_product_root(v * v.T)
        assert not is_explicit_matrix(root)
        assert root.shape == (2, 1)
        assert str(root).startswith("OuterProductRoot(")
        assert root.subs(x, 3) == Matrix([3, 0])


class TestIsRealMatrix:
    def test_numeric(self):
        assert is_real_matrix(Matrix([[1, 2], [3, 4]])) is True
        assert is_real_matrix(Matrix([[1, 2], [3, I]])) is False

    def test_symbolic(self):
        assert is_real_matrix(Matrix([Symbol("x", real=True)])) is True
        assert is_real_matrix(Matrix([Symbol("x")])) is None
        assert is_real_matrix(Matrix([Symbol("x", nonzero=True) * I])) is False

    def test_matrix_expression(self):
        assert is_real_matrix(Identity(2)) is True
        assert is_real_matrix(Transpose(ImmutableMatrix([I, 0]))) is False
        assert is_real_matrix(MatrixSymbol("M", 2, 2)) is None


class TestIsDefinite:
    def test_non_square(self):
        assert is_definite_matrix(Matrix([1, 2])) is False

    def test_non_symmetric(self):
        assert is_definite_matrix(Matrix([[1, 2], [3, 4]])) is False

    def test_1x1_numeric(self):
        assert is_definite_matrix(Matrix([1]))
        assert is_definite_matrix(Matrix([-1]))
        assert is_definite_matrix(Matrix([0])) is False

    def test_1x1_symbolic(self):
        assert is_definite_matrix(Matrix([Symbol("x", positive=True)]))
        assert is_definite_matrix(Matrix([Symbol("x")])) is None

    def test_2x2_numeric(self):
        assert is_definite_matrix(Matrix.eye(2))
        assert is_definite_matrix(-Matrix.eye(2))
        assert is_definite_matrix(Matrix([[2, 1], [1, 2]]))
        assert is_definite_matrix(Matrix([[1, 2], [2, 1]])) is False
        assert is_definite_matrix(Matrix([[2, 1], [1, 0]])) is False
        assert is_definite_matrix(Matrix([[-2, 1], [1, -2]]))

    def test_2x2_symbolic(self):
        x = Symbol("x", positive=True)
        assert is_definite_matrix(Matrix([[x, 0], [0, x]]))
        assert is_definite_matrix(Matrix([[x, 1], [1, x]])) is None
        assert is_definite_matrix(Matrix([[x, 1], [1, 0]])) is False
        assert is_definite_matrix(Matrix([[1, x], [x, -1]])) is False

    def test_3x3_diagonal_symbolic(self):
        x, y, z = symbols("x:z", positive=True)
        assert is_definite_matrix(Matrix.diag([x, y, z]))
        assert is_definite_matrix(Matrix.diag([-x, -y, -z]))
        assert is_definite_matrix(Matrix.diag([x, y, -z])) is False
        assert is_definite_matrix(Matrix.diag([x, y, 0])) is False

        r = Symbol("r", real=True)
        assert is_definite_matrix(Matrix.diag([r, 1, -1])) is False
        assert is_definite_matrix(Matrix.diag([r, -1, -1])) is None  # definite iff r<0

        n = Symbol("n", negative=True)
        assert is_definite_matrix(Matrix.diag([n, -1, -1])) is True

    def test_3x3_symbolic(self):
        a, b, c, d, e, f = symbols("a:f")
        assert is_definite_matrix(Matrix([[a, b, d], [b, c, e], [d, e, f]])) is None
        assert is_definite_matrix(Matrix([[a, b, d], [b, c, e], [d, e, 0]])) is False
        assert is_definite_matrix(Matrix([[0, b, d], [b, c, e], [d, e, f]])) is False

    def test_simplifier(self):
        a, b = symbols("a b", positive=True)
        # (a + b)² - a² = b·(2a + b) > 0, but only visible after factoring
        positive = (a + b) ** 2 - a**2
        assert is_definite_matrix(Matrix.diag([positive, 1])) is None
        assert is_definite_matrix(Matrix.diag([positive, 1]), simplifier=factor)
        assert is_definite_matrix(Matrix.diag([-positive, -1])) is None
        assert is_definite_matrix(Matrix.diag([-positive, -1]), simplifier=factor)


class TestIsFullRank:
    def test_numeric_square_matrix(self):
        assert is_full_rank(Matrix([[1, 2], [3, 4]])) is True
        assert is_full_rank(Matrix([[1, 2], [2, 4]])) is False

    def test_numeric_rect_matrix(self):
        assert is_full_rank(Matrix([[0, 1, 2], [1, 2, 3]])) is True
        assert is_full_rank(Matrix([[0, 1, 2], [1, 2, 3]]).T) is True
        assert is_full_rank(Matrix([[1, 2, 3], [2, 4, 6]])) is False
        assert is_full_rank(Matrix([[1, 2, 3], [2, 4, 6]]).T) is False

    def test_complex_matrix(self):
        # Full rank, despite Mᵀ·M = 1² + 𝑖² = 0
        assert is_full_rank(Matrix([1, I])) is True

    def test_complex_square_matrix(self):
        assert is_full_rank(Matrix.diag(1, I)) is True
        assert is_full_rank(Matrix([[1, I], [I, -1]])) is False

    def test_symbolic_complex_matrix(self):
        # Nonzero for every x, despite Mᵀ·M = x² vanishing at x = 0
        assert is_full_rank(Matrix([1, I, Symbol("x")])) is True

    def test_symbolic_square_matrix(self):
        x = Symbol("x")
        assert is_full_rank(Matrix([[x, x + 1], [x + 1, x + 2]])) is True
        assert is_full_rank(Matrix([[x, 2 * x], [3, 6]])) is False

    def test_symbolic_rect_matrix(self):
        x = Symbol("x")

        full_rank_matrix = Matrix([[x, x + 1, x + 2], [x + 1, x + 2, x + 3]])
        assert is_full_rank(full_rank_matrix) is True
        assert is_full_rank(full_rank_matrix.T) is True

        lin_dep_matrix = Matrix([[x, x * 2, x * 3], [2, 4, 6]])
        assert is_full_rank(lin_dep_matrix) is False
        assert is_full_rank(lin_dep_matrix.T) is False

    def test_custom_simplifier(self):
        x, y = symbols("x y", real=True)
        m = Matrix([[1, sqrt(x)], [sqrt(y), sqrt(x * y)]])

        # The determinant can only be simplified to 0 when x ≥ 0 and y ≥ 0
        assert is_full_rank(m) is None
        assert is_full_rank(m, simplifier=lambda e: e.powsimp(force=True)) is False
