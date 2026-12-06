import pytest
from sympy import Abs, Expr, I, Matrix, Piecewise, S, Symbol, im, re

from lib.math import sqrt_complex
from lib.matrix import outer_product_root


class TestSqrtComplex:
    # (z, sqrt(z)) pairs covering zero, both real half-axes and both half-planes.
    SQUARE_ROOTS = (
        (S(0), S(0)),
        (S(4), S(2)),
        (S(-4), 2 * I),
        (3 + 4 * I, 2 + I),
        (3 - 4 * I, 2 - I),
        (-3 - 4 * I, 1 - 2 * I),
    )

    @pytest.mark.parametrize(("z", "root"), SQUARE_ROOTS)
    def test_numbers(self, z: Expr, root: Expr):
        x, y = sqrt_complex(z)
        assert x == re(root)
        assert y == im(root)

    @pytest.mark.parametrize(("z_value", "root"), SQUARE_ROOTS)
    def test_substituted_later(self, z_value: Expr, root: Expr):
        z = Symbol("z")
        x, y = sqrt_complex(z)
        assert y.has(Piecewise)
        assert x.subs(z, z_value) == re(root)
        assert y.subs(z, z_value) == im(root)

    @pytest.mark.parametrize("z", [z for z, _ in SQUARE_ROOTS])
    def test_outer_product_root_identity(self, z: Expr):
        root = Matrix(sqrt_complex(z))
        x, y = z.as_real_imag()
        outer_square = Matrix([[Abs(z) + x, y], [y, Abs(z) - x]]) / 2
        assert outer_square == root * root.T
        assert outer_product_root(outer_square) == root
