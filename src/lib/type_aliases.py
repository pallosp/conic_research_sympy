from collections.abc import Callable

from sympy import Expr, MatrixBase

#: A real scalar: a SymPy expression or a Python `int` or `float`. Functions
#: convert numbers to SymPy expressions as needed.
#:
#: As a type argument, it marks geometric objects with real coordinates or
#: coefficients. It's the default, so `Conic` means `Conic[Real]`.
type Real = Expr | int | float

#: A scalar that may be complex: a SymPy expression or a Python `int`, `float`
#: or `complex`. Functions convert numbers to SymPy expressions as needed.
#:
#: As a type argument, it marks geometric objects whose coordinates or
#: coefficients may be complex. For example, `Conic[Complex]` is a conic whose
#: coefficients may be complex. Type checkers tell real and complex values apart
#: only for Python numbers, e.g. they reject `(1j, 0)` as a real `Point`. For
#: SymPy values, [is_real_matrix](#matrix.is_real_matrix) tells at runtime.
#:
#: Circles and perpendicularity extend to complex coordinates through the
#: [circular points](#point.CIRCULAR_POINTS). Distances don't: they take real
#: arguments.
#:
#: Generic functions declare a type parameter `F: Real | Complex`, for the field
#: ℝ or ℂ, to return real objects for real arguments:
#: ```python
#: def pole_point[F: Real | Complex](conic: Conic[F], line: Line[F]) -> PointVector[F]
#: ```
type Complex = Expr | int | float | complex

#: A point given by its Euclidean coordinates `(x, y)` or its homogeneous
#: coordinates `(x, y, z)`, as a tuple, a list or a column vector. The
#: coordinates of a `Point[Complex]` may be complex.
type Point[F: (Real | Complex) = Real] = (
    MatrixBase
    | tuple[F, F]
    | tuple[F, F, F]
    # Lists are invariant, so list[F] alone would reject e.g. list[Expr].
    # list[Real] makes Point[Real] a subtype of Point[Complex].
    | list[Expr]
    | list[int]
    | list[float]
    | list[Real]
    | list[F]
)

#: Same as [Point](#type_aliases.Point), but conveys that the point is
#: expected to be finite, i.e. not an ideal point.
type FinitePoint[F: (Real | Complex) = Real] = Point[F]

#: A point as a homogeneous 3D column vector `(x, y, z)ᵀ`. Functions that
#: return projective points use this type; those returning Euclidean
#: coordinates return a 2D `Matrix` instead, except
#: [point_to_xy](#point.point_to_xy), which returns a tuple. The coordinates
#: of a `PointVector[Complex]` may be complex.
type PointVector[F: (Real | Complex) = Real] = MatrixBase

#: A direction given by a 2D vector `(dx, dy)` or by the ideal point
#: `(dx, dy, 0)`, as a tuple, a list or a column vector. The vector's length
#: doesn't matter, only its direction.
type Direction = (
    MatrixBase
    | tuple[Real, Real]
    | tuple[Real, Real, Real]
    # Lists are invariant, so list[Real] alone would reject e.g. list[Expr].
    | list[Expr]
    | list[int]
    | list[float]
    | list[Real]
)

#: A projective line `ax + by + c = 0`, represented as the 3D column vector
#: `(a, b, c)ᵀ`. The coefficients of a `Line[Complex]` may be complex.
type Line[F: (Real | Complex) = Real] = MatrixBase

#: A conic section `ax² + 2bxy + cy² + 2dx + 2ey + f = 0`, represented as the
#: 3x3 symmetric matrix `[[a, b, d], [b, c, e], [d, e, f]]`. The coefficients
#: are real, except in a `Conic[Complex]`. Real conics include the
#: [imaginary ellipses](#conic_classes.is_imaginary_ellipse), whose points are
#: all complex.
type Conic[F: (Real | Complex) = Real] = MatrixBase

#: A conic in polar parametric form, represented as a 3x3 matrix `M` such that
#: `M * (cos θ, sin θ, 1)ᵀ` traces the homogeneous coordinates of its points.
type PolarConic = MatrixBase

#: A projective transformation of the plane, represented as a 3x3 matrix that
#: maps the homogeneous coordinates of points.
type Transformation = MatrixBase

#: A function that simplifies a SymPy expression, such as `expand`, `factor`
#: or `simplify`. Predicates apply it to polynomials before checking their
#: signs, which may turn an undecidable result into a decidable one.
type Simplifier = Callable[[Expr], Expr]
