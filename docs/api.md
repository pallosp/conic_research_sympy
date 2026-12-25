# Table of Contents

* [type\_aliases](#type_aliases)
  * [Real](#type_aliases.Real)
  * [Complex](#type_aliases.Complex)
  * [Point](#type_aliases.Point)
  * [FinitePoint](#type_aliases.FinitePoint)
  * [PointVector](#type_aliases.PointVector)
  * [Direction](#type_aliases.Direction)
  * [Line](#type_aliases.Line)
  * [Conic](#type_aliases.Conic)
  * [PolarConic](#type_aliases.PolarConic)
  * [Transformation](#type_aliases.Transformation)
  * [Simplifier](#type_aliases.Simplifier)
* [math](#math)
  * [sqrt\_complex](#math.sqrt_complex)
* [matrix](#matrix)
  * [is\_nonzero\_multiple](#matrix.is_nonzero_multiple)
  * [is\_positive\_multiple](#matrix.is_positive_multiple)
  * [conic\_matrix](#matrix.conic_matrix)
  * [conic\_coefficients](#matrix.conic_coefficients)
  * [quadratic\_form](#matrix.quadratic_form)
  * [scale\_to\_length](#matrix.scale_to_length)
  * [MatrixFunction](#matrix.MatrixFunction)
  * [skew\_matrix](#matrix.skew_matrix)
  * [pivot\_column](#matrix.pivot_column)
  * [pivot\_column\_and\_row](#matrix.pivot_column_and_row)
  * [outer\_product\_root](#matrix.outer_product_root)
  * [is\_real\_matrix](#matrix.is_real_matrix)
  * [is\_definite\_matrix](#matrix.is_definite_matrix)
  * [is\_full\_rank](#matrix.is_full_rank)
* [point](#point)
  * [ZERO\_POINT](#point.ZERO_POINT)
  * [ORIGIN](#point.ORIGIN)
  * [CIRCULAR\_POINTS](#point.CIRCULAR_POINTS)
  * [ideal\_point](#point.ideal_point)
  * [ideal\_point\_on\_line](#point.ideal_point_on_line)
  * [point\_to\_xy](#point.point_to_xy)
  * [direction\_to\_xy](#point.direction_to_xy)
  * [point\_to\_vec3](#point.point_to_vec3)
  * [centroid](#point.centroid)
  * [perpendicular\_foot](#point.perpendicular_foot)
* [line](#line)
  * [horizontal\_line](#line.horizontal_line)
  * [vertical\_line](#line.vertical_line)
  * [line\_between](#line.line_between)
  * [parallel\_line](#line.parallel_line)
  * [offset\_line](#line.offset_line)
  * [perpendicular\_line](#line.perpendicular_line)
  * [line\_through\_point](#line.line_through_point)
  * [angle\_bisector](#line.angle_bisector)
  * [perpendicular\_bisector](#line.perpendicular_bisector)
  * [line\_normal](#line.line_normal)
  * [are\_parallel](#line.are_parallel)
  * [are\_perpendicular](#line.are_perpendicular)
  * [is\_isotropic\_line](#line.is_isotropic_line)
  * [ZERO\_LINE](#line.ZERO_LINE)
  * [IDEAL\_LINE](#line.IDEAL_LINE)
  * [X\_AXIS](#line.X_AXIS)
  * [Y\_AXIS](#line.Y_AXIS)
* [polygon](#polygon)
  * [signed\_area](#polygon.signed_area)
* [triangle](#triangle)
  * [circumcircle](#triangle.circumcircle)
  * [circumcenter](#triangle.circumcenter)
  * [steiner\_ellipse](#triangle.steiner_ellipse)
  * [steiner\_inellipse](#triangle.steiner_inellipse)
* [conic](#conic)
  * [conic\_from\_poly](#conic.conic_from_poly)
  * [conic\_through\_points](#conic.conic_through_points)
  * [conics\_from\_points\_and\_tangent](#conic.conics_from_points_and_tangent)
  * [conic\_from\_focus\_and\_directrix](#conic.conic_from_focus_and_directrix)
  * [eccentricity](#conic.eccentricity)
  * [focal\_parameter](#conic.focal_parameter)
  * [focal\_length](#conic.focal_length)
  * [latus\_rectum](#conic.latus_rectum)
  * [focal\_axis](#conic.focal_axis)
  * [conjugate\_axis](#conic.conjugate_axis)
  * [directrix\_pair\_conic](#conic.directrix_pair_conic)
  * [directrices](#conic.directrices)
  * [ideal\_points](#conic.ideal_points)
  * [projective\_conic\_center](#conic.projective_conic_center)
  * [pole\_point](#conic.pole_point)
  * [polar\_line](#conic.polar_line)
  * [tangent\_pair\_conic](#conic.tangent_pair_conic)
  * [tangents\_through\_point](#conic.tangents_through_point)
* [conic\_classes](#conic_classes)
  * [is\_degenerate](#conic_classes.is_degenerate)
  * [is\_nondegenerate](#conic_classes.is_nondegenerate)
  * [is\_central\_conic](#conic_classes.is_central_conic)
  * [is\_finite\_conic](#conic_classes.is_finite_conic)
  * [is\_imaginary\_ellipse](#conic_classes.is_imaginary_ellipse)
  * [is\_ellipse](#conic_classes.is_ellipse)
  * [is\_circle](#conic_classes.is_circle)
  * [is\_complex\_circle](#conic_classes.is_complex_circle)
  * [is\_parabola](#conic_classes.is_parabola)
  * [is\_complex\_parabola](#conic_classes.is_complex_parabola)
  * [is\_hyperbola](#conic_classes.is_hyperbola)
  * [is\_rectangular\_hyperbola](#conic_classes.is_rectangular_hyperbola)
  * [is\_circular](#conic_classes.is_circular)
  * [is\_line\_pair](#conic_classes.is_line_pair)
  * [is\_double\_line](#conic_classes.is_double_line)
  * [is\_complex\_double\_line](#conic_classes.is_complex_double_line)
  * [is\_point\_conic](#conic_classes.is_point_conic)
  * [is\_finite\_point\_conic](#conic_classes.is_finite_point_conic)
  * [is\_ideal\_point\_conic](#conic_classes.is_ideal_point_conic)
* [degenerate\_conic](#degenerate_conic)
  * [ZERO\_CONIC](#degenerate_conic.ZERO_CONIC)
  * [DOUBLE\_IDEAL\_LINE](#degenerate_conic.DOUBLE_IDEAL_LINE)
  * [line\_pair\_conic](#degenerate_conic.line_pair_conic)
  * [double\_line\_conic](#degenerate_conic.double_line_conic)
  * [point\_conic](#degenerate_conic.point_conic)
  * [split\_to\_lines](#degenerate_conic.split_to_lines)
  * [extract\_point](#degenerate_conic.extract_point)
* [conic\_direction](#conic_direction)
  * [ConicNormFactor](#conic_direction.ConicNormFactor)
  * [hyperbola\_sign](#conic_direction.hyperbola_sign)
  * [focal\_axis\_direction](#conic_direction.focal_axis_direction)
  * [conjugate\_axis\_direction](#conic_direction.conjugate_axis_direction)
  * [focal\_eigenvalue](#conic_direction.focal_eigenvalue)
  * [conjugate\_eigenvalue](#conic_direction.conjugate_eigenvalue)
* [central\_conic](#central_conic)
  * [conic\_from\_foci\_and\_radius](#central_conic.conic_from_foci_and_radius)
  * [conic\_from\_center\_and\_points](#central_conic.conic_from_center_and_points)
  * [conic\_center](#central_conic.conic_center)
  * [primary\_radius](#central_conic.primary_radius)
  * [secondary\_radius](#central_conic.secondary_radius)
  * [radius\_in\_direction](#central_conic.radius_in_direction)
  * [linear\_eccentricity](#central_conic.linear_eccentricity)
  * [center\_directrix\_distance](#central_conic.center_directrix_distance)
  * [center\_to\_focus\_vector](#central_conic.center_to_focus_vector)
  * [central\_conic\_foci](#central_conic.central_conic_foci)
  * [central\_conic\_directrices](#central_conic.central_conic_directrices)
  * [center\_to\_vertex\_vector](#central_conic.center_to_vertex_vector)
  * [central\_conic\_vertices](#central_conic.central_conic_vertices)
  * [center\_to\_covertex\_vector](#central_conic.center_to_covertex_vector)
  * [central\_conic\_covertices](#central_conic.central_conic_covertices)
  * [shrink\_conic\_to\_zero](#central_conic.shrink_conic_to_zero)
* [circle](#circle)
  * [circle](#circle.circle)
  * [circle\_radius](#circle.circle_radius)
  * [director\_circle](#circle.director_circle)
  * [UNIT\_CIRCLE](#circle.UNIT_CIRCLE)
  * [IMAGINARY\_UNIT\_CIRCLE](#circle.IMAGINARY_UNIT_CIRCLE)
* [ellipse](#ellipse)
  * [ellipse](#ellipse.ellipse)
  * [ellipse\_from\_foci\_and\_point](#ellipse.ellipse_from_foci_and_point)
* [hyperbola](#hyperbola)
  * [UNIT\_HYPERBOLA](#hyperbola.UNIT_HYPERBOLA)
  * [hyperbola\_from\_foci\_and\_point](#hyperbola.hyperbola_from_foci_and_point)
  * [asymptote\_focal\_axis\_angle](#hyperbola.asymptote_focal_axis_angle)
  * [asymptote\_conic](#hyperbola.asymptote_conic)
* [parabola](#parabola)
  * [parabolas\_through\_points](#parabola.parabolas_through_points)
  * [parabola\_directrix](#parabola.parabola_directrix)
  * [parabola\_focus](#parabola.parabola_focus)
  * [parabola\_vertex](#parabola.parabola_vertex)
  * [parabola\_direction](#parabola.parabola_direction)
  * [parabola\_axis](#parabola.parabola_axis)
  * [parabola\_focal\_parameter](#parabola.parabola_focal_parameter)
  * [parabola\_focal\_param\_vector](#parabola.parabola_focal_param_vector)
  * [parabola\_focal\_length](#parabola.parabola_focal_length)
  * [parabola\_latus\_rectum](#parabola.parabola_latus_rectum)
* [polar\_conic](#polar_conic)
  * [POLAR\_UNIT\_CIRCLE](#polar_conic.POLAR_UNIT_CIRCLE)
  * [PolarStart](#polar_conic.PolarStart)
  * [point\_at\_angle](#polar_conic.point_at_angle)
  * [angle\_at\_point](#polar_conic.angle_at_point)
  * [tangent\_at\_angle](#polar_conic.tangent_at_angle)
  * [curvature\_sign\_at\_angle](#polar_conic.curvature_sign_at_angle)
  * [polar\_conic\_center](#polar_conic.polar_conic_center)
  * [antipodal\_center](#polar_conic.antipodal_center)
  * [conic\_from\_polar\_matrix](#polar_conic.conic_from_polar_matrix)
  * [ellipse\_to\_polar\_matrix](#polar_conic.ellipse_to_polar_matrix)
  * [hyperbola\_to\_polar\_matrix](#polar_conic.hyperbola_to_polar_matrix)
  * [parabola\_to\_polar\_matrix](#polar_conic.parabola_to_polar_matrix)
  * [rotate\_polar\_param](#polar_conic.rotate_polar_param)
* [distance](#distance)
  * [point\_point\_distance](#distance.point_point_distance)
  * [point\_line\_distance](#distance.point_line_distance)
  * [parallel\_line\_distance](#distance.parallel_line_distance)
* [incidence](#incidence)
  * [line\_contains\_point](#incidence.line_contains_point)
  * [conic\_contains\_point](#incidence.conic_contains_point)
  * [conic\_contains\_line](#incidence.conic_contains_line)
  * [is\_tangent](#incidence.is_tangent)
  * [is\_inside](#incidence.is_inside)
  * [is\_outside](#incidence.is_outside)
  * [polar\_conic\_contains\_point](#incidence.polar_conic_contains_point)
  * [is\_inside\_polar\_conic](#incidence.is_inside_polar_conic)
  * [is\_outside\_polar\_conic](#incidence.is_outside_polar_conic)
  * [are\_collinear](#incidence.are_collinear)
  * [are\_concurrent](#incidence.are_concurrent)
  * [are\_on\_same\_conic](#incidence.are_on_same_conic)
  * [are\_cocircular](#incidence.are_cocircular)
* [intersection](#intersection)
  * [line\_x\_line](#intersection.line_x_line)
  * [conic\_x\_line](#intersection.conic_x_line)
* [transform](#transform)
  * [transform\_point](#transform.transform_point)
  * [transform\_line](#transform.transform_line)
  * [transform\_conic](#transform.transform_conic)
  * [transform\_polar\_conic](#transform.transform_polar_conic)
  * [translate](#transform.translate)
  * [rotate](#transform.rotate)
  * [reflect\_to\_line](#transform.reflect_to_line)
  * [scale\_xy](#transform.scale_xy)
  * [scale](#transform.scale)
  * [homography\_from\_samples](#transform.homography_from_samples)
* [transform\_classes](#transform_classes)
  * [is\_homography](#transform_classes.is_homography)
  * [is\_affine\_transform](#transform_classes.is_affine_transform)
  * [is\_similarity](#transform_classes.is_similarity)
  * [is\_congruence](#transform_classes.is_congruence)
  * [is\_involution](#transform_classes.is_involution)

<a id="type_aliases"></a>

# type\_aliases

<a id="type_aliases.Real"></a>

#### Real

A real scalar: a SymPy expression or a Python `int` or `float`. Functions
convert numbers to SymPy expressions as needed.

As a type argument, it marks geometric objects with real coordinates or
coefficients. It's the default, so `Conic` means `Conic[Real]`.

<a id="type_aliases.Complex"></a>

#### Complex

A scalar that may be complex: a SymPy expression or a Python `int`, `float`
or `complex`. Functions convert numbers to SymPy expressions as needed.

As a type argument, it marks geometric objects whose coordinates or
coefficients may be complex. For example, `Conic[Complex]` is a conic whose
coefficients may be complex. Type checkers tell real and complex values apart
only for Python numbers, e.g. they reject `(1j, 0)` as a real `Point`. For
SymPy values, [is_real_matrix](#matrix.is_real_matrix) tells at runtime.

Circles and perpendicularity extend to complex coordinates through the
[circular points](#point.CIRCULAR_POINTS). Distances don't: they take real
arguments.

Generic functions declare a type parameter `F: Real | Complex`, for the field
ℝ or ℂ, to return real objects for real arguments:
```python
def pole_point[F: Real | Complex](conic: Conic[F], line: Line[F]) -> PointVector[F]
```

<a id="type_aliases.Point"></a>

#### Point

A point given by its Euclidean coordinates `(x, y)` or its homogeneous
coordinates `(x, y, z)`, as a tuple, a list or a column vector. The
coordinates of a `Point[Complex]` may be complex.

<a id="type_aliases.FinitePoint"></a>

#### FinitePoint

Same as [Point](#type_aliases.Point), but conveys that the point is
expected to be finite, i.e. not an ideal point.

<a id="type_aliases.PointVector"></a>

#### PointVector

A point as a homogeneous 3D column vector `(x, y, z)ᵀ`. Functions that
return projective points use this type; those returning Euclidean
coordinates return a 2D `Matrix` instead, except
[point_to_xy](#point.point_to_xy), which returns a tuple. The coordinates
of a `PointVector[Complex]` may be complex.

<a id="type_aliases.Direction"></a>

#### Direction

A direction given by a 2D vector `(dx, dy)` or by the ideal point
`(dx, dy, 0)`, as a tuple, a list or a column vector. The vector's length
doesn't matter, only its direction.

<a id="type_aliases.Line"></a>

#### Line

A projective line `ax + by + c = 0`, represented as the 3D column vector
`(a, b, c)ᵀ`. The coefficients of a `Line[Complex]` may be complex.

<a id="type_aliases.Conic"></a>

#### Conic

A conic section `ax² + 2bxy + cy² + 2dx + 2ey + f = 0`, represented as the
3x3 symmetric matrix `[[a, b, d], [b, c, e], [d, e, f]]`. The coefficients
are real, except in a `Conic[Complex]`. Real conics include the
[imaginary ellipses](#conic_classes.is_imaginary_ellipse), whose points are
all complex.

<a id="type_aliases.PolarConic"></a>

#### PolarConic

A conic in polar parametric form, represented as a 3x3 matrix `M` such that
`M * (cos θ, sin θ, 1)ᵀ` traces the homogeneous coordinates of its points.

<a id="type_aliases.Transformation"></a>

#### Transformation

A projective transformation of the plane, represented as a 3x3 matrix that
maps the homogeneous coordinates of points.

<a id="type_aliases.Simplifier"></a>

#### Simplifier

A function that simplifies a SymPy expression, such as `expand`, `factor`
or `simplify`. Predicates apply it to polynomials before checking their
signs, which may turn an undecidable result into a decidable one.

<a id="math"></a>

# math

<a id="math.sqrt_complex"></a>

#### sqrt\_complex

```python
def sqrt_complex(z: Expr) -> tuple[Expr, Expr]
```

([source](../src/lib/math.py#L4))

Computes the principal square root of a complex number.

Returns `(re(√z), im(√z))` expressed with `sqrt` and `Piecewise`. If the sign of
`im(z)` is unknown, `Piecewise` stays unevaluated.

Unlike `sqrt(z).as_real_imag()`, which goes through `atan2(im(z), re(z))`, it
doesn't become `nan` when `z` is substituted with 0 later. See
https://github.com/sympy/sympy/issues/29000 for more details.

*Identities*:
- sqrt_complex(z) = [outer_product_root](#matrix.outer_product_root)([[|z| +
  re(z), im(z)], [im(z), |z| - re(z)]] / 2)

<a id="matrix"></a>

# matrix

<a id="matrix.is_nonzero_multiple"></a>

#### is\_nonzero\_multiple

```python
def is_nonzero_multiple(
    m1: MatrixBase | MatrixExpr | Sequence[Complex],
    m2: MatrixBase | MatrixExpr | Sequence[Complex],
) -> bool | None
```

([source](../src/lib/matrix.py#L31))

Tells whether two matrices are non-zero scalar multiples of each other.

Treats lists and tuples as column vectors, and compares unevaluated matrix
expressions element-wise. Returns `None` if undecidable.

<a id="matrix.is_positive_multiple"></a>

#### is\_positive\_multiple

```python
def is_positive_multiple(
    m1: MatrixBase | MatrixExpr | Sequence[Complex],
    m2: MatrixBase | MatrixExpr | Sequence[Complex],
) -> bool | None
```

([source](../src/lib/matrix.py#L109))

Tells whether two matrices are positive scalar multiples of each other.

Treats lists and tuples as column vectors, and compares unevaluated matrix
expressions element-wise. Returns `None` if undecidable.

<a id="matrix.conic_matrix"></a>

## conic\_matrix

```python
def conic_matrix[F: Real | Complex](a: F, b: F, c: F, d: F, e: F, f: F) -> Conic[F]
```

([source](../src/lib/matrix.py#L150))

Builds a 3x3 symmetric conic matrix from its elements.

The conic equation looks like this:
```
        [a b d] [x]
[x y 1] [b c e] [y] = 0
        [d e f] [1]
```

or in expanded form `ax² + 2bxy + cy² + 2dx + 2ey + f = 0`

<a id="matrix.conic_coefficients"></a>

#### conic\_coefficients

```python
def conic_coefficients(
    conic: Conic[Complex],
) -> tuple[Expr, Expr, Expr, Expr, Expr, Expr]
```

([source](../src/lib/matrix.py#L167))

Returns the elements `(a, b, c, d, e, f)` of a conic matrix.

It's the inverse of [conic_matrix](#matrix.conic_matrix).

<a id="matrix.quadratic_form"></a>

#### quadratic\_form

```python
def quadratic_form(
    sym_matrix: MatrixBase | MatrixExpr, vector: MatrixBase | MatrixExpr
) -> Expr
```

([source](../src/lib/matrix.py#L178))

Computes the quadratic form for a n⨯n symmetric matrix and an n-element column
vector.

Use case: when `sym_matrix` and `vector` represent a conic and a projective point,
respectively, the quadratic form is zero iff the point is on the conic.

The elements of `MatrixExpr` arguments appear as `MatrixElement`s in the result.

*Formula*: `vᵀ·M·v`

<a id="matrix.scale_to_length"></a>

#### scale\_to\_length

```python
def scale_to_length(vector: MatrixBase, length: Real) -> MatrixBase
```

([source](../src/lib/matrix.py#L195))

Scales a nonzero vector to the given length, keeping its direction.

A negative length reverses the direction. The result is a `nan` vector for zero
vectors.

*Formula*: `v · length / |v|`

<a id="matrix.MatrixFunction"></a>

## MatrixFunction

```python
class MatrixFunction(MatrixExpr)
```

([source](../src/lib/matrix.py#L221))

Base class of matrix valued functions of a matrix, which stay unevaluated until
the result can be determined.

Subclasses implement
- `eval(cls, matrix)` as a class method, returning the result or `None` if it
  depends on undecidable assumptions, like `sympy.Function.eval`;
- the `shape` property of the result.

The argument may be an unevaluated `MatrixExpr` itself. Unevaluated instances are
`MatrixExpr`s too. Substitutions such as `subs` rebuild them, which retries the
evaluation.

<a id="matrix.MatrixFunction.__new__"></a>

#### MatrixFunction.\_\_new\_\_

```python
def __new__(
    cls, matrix: MatrixBase | MatrixExpr, *, evaluate: bool = True
) -> MatrixBase | Self
```

([source](../src/lib/matrix.py#L249))

Evaluates the function if possible, unless `evaluate` is false.

<a id="matrix.MatrixFunction.matrix"></a>

#### MatrixFunction.matrix

```python
@property
def matrix() -> MatrixBase | MatrixExpr
```

([source](../src/lib/matrix.py#L265))

The argument of the function.

<a id="matrix.skew_matrix"></a>

#### skew\_matrix

```python
def skew_matrix(vector3: MatrixBase | MatrixExpr) -> MatrixBase | SkewMatrix
```

([source](../src/lib/matrix.py#L311))

Creates a skew-symmetric matrix from a 3D column vector.

Properties:
- The matrix turns cross products into matrix products: `skew(v)·w = v⨯w`
- The skew matrix of a cross product `skew(v⨯w)` expands to `w·vᵀ - v·wᵀ`

Returns an explicit matrix for an explicit vector, and an unevaluated `SkewMatrix`
for a matrix expression.

<a id="matrix.pivot_column"></a>

#### pivot\_column

```python
def pivot_column(matrix: MatrixBase | MatrixExpr) -> MatrixBase | PivotColumn
```

([source](../src/lib/matrix.py#L358))

Returns the column of a matrix for its first provably nonzero element.

The result is a zero vector in case of a zero matrix.

Returns an unevaluated column vector shaped `MatrixExpr` if none of the elements can
be proven non-zero.

[pivot_column_and_row](#matrix.pivot_column_and_row) also returns the row of the
same pivot.

<a id="matrix.pivot_column_and_row"></a>

#### pivot\_column\_and\_row

```python
def pivot_column_and_row(
    matrix: MatrixBase | MatrixExpr,
) -> tuple[MatrixBase | PivotColumn, MatrixBase | TransposedPivotRow]
```

([source](../src/lib/matrix.py#L372))

Returns the column and the transposed row of a matrix for its first provably
nonzero element, i.e. two column vectors.

The column is the same as [pivot_column](#matrix.pivot_column)`(matrix)`.

Returns unevaluated column vector shaped `MatrixExpr`s if none of the elements can
be proven non-zero.

<a id="matrix.outer_product_root"></a>

#### outer\_product\_root

```python
def outer_product_root(
    matrix: MatrixBase | MatrixExpr,
) -> MatrixBase | OuterProductRoot
```

([source](../src/lib/matrix.py#L418))

Finds a vector `v` such that `v·vᵀ` equals the given symmetric matrix.

Such a vector exists iff the matrix has rank ≤ 1. It is unique up to sign, and may
be complex. The result is unspecified for other matrices.

Returns a zero vector in case of a zero matrix, or an unevaluated column vector
shaped `MatrixExpr` if none of the diagonal elements can be proven to be non-zero.

*Formula*: `M.col(i) / √Mᵢᵢ` for any `i` with `Mᵢᵢ ≠ 0`, since
`(v·vᵀ).col(i) = v·vᵢ` and `(v·vᵀ)ᵢᵢ = vᵢ²`.

<a id="matrix.is_real_matrix"></a>

#### is\_real\_matrix

```python
def is_real_matrix(matrix: MatrixBase | MatrixExpr) -> bool | None
```

([source](../src/lib/matrix.py#L435))

Checks if all elements of a matrix are real.

Checks unevaluated matrix expressions element-wise. Returns a bool or `None` if
undecidable.

<a id="matrix.is_definite_matrix"></a>

#### is\_definite\_matrix

```python
def is_definite_matrix(
    matrix: MatrixBase, *, simplifier: Simplifier = lambda expr: expr
) -> bool | None
```

([source](../src/lib/matrix.py#L446))

Checks if a real matrix is either positive or negative definite.

Takes an optional `simplifier` callback that simplifies the diagonal elements and
the leading principal minors before their signs get checked. Returns a bool or
`None` if the definitess can't be decided.

<a id="matrix.is_full_rank"></a>

#### is\_full\_rank

```python
def is_full_rank(matrix: MatrixBase, *, simplifier: Simplifier = expand) -> bool | None
```

([source](../src/lib/matrix.py#L485))

Tells whether a matrix has full rank.

Takes an optional `simplifier` callback that simplifies the determinant before it
gets compared to zero. Returns `None` if the result is undecidable.

*Algorithm*: checks whether the determinant of the matrix, or of its
[Gram matrix](https://en.wikipedia.org/wiki/Gram_matrix) if it's not square, is
nonzero.

<a id="point"></a>

# point

<a id="point.ZERO_POINT"></a>

#### ZERO\_POINT

The zero vector `(0 : 0 : 0)`. It doesn't represent any point. Functions
return it when the resulting point is undefined.

<a id="point.ORIGIN"></a>

#### ORIGIN

The point at (0, 0)

<a id="point.CIRCULAR_POINTS"></a>

#### CIRCULAR\_POINTS

The circular points at infinity `(1 : i : 0)` and `(1 : -i : 0)`, also
known as cyclic or isotropic points. They are complex conjugates of each
other, and define Euclidean notions projectively, also for complex
coordinates:
 - [Circular conics](#conic_classes.is_circular) are exactly the conics
   whose [ideal points](#conic.ideal_points) they are.
 - Two lines are perpendicular if the
   [orthogonal involution](https://mathworld.wolfram.com/OrthogonalInvolution.html),
   whose fixed points are the circular points, pairs their ideal points,
   i.e. `a₁a₂ + b₁b₂ = 0`.
 - The finite lines through them,
   [isotropic lines](#line.is_isotropic_line), are perpendicular to
   themselves.

https://en.wikipedia.org/wiki/Circular_points_at_infinity

<a id="point.ideal_point"></a>

## ideal\_point

```python
def ideal_point[F: Real | Complex](x: F, y: F) -> PointVector[F]
```

([source](../src/lib/point.py#L44))

Creates an ideal point at the given direction.

<a id="point.ideal_point_on_line"></a>

## ideal\_point\_on\_line

```python
def ideal_point_on_line[F: Real | Complex](line: Line[F]) -> PointVector[F]
```

([source](../src/lib/point.py#L49))

Returns the coordinates of the ideal point on the line.

The first two coordinates specify the line's direction. The third one is always
zero.

If the line is the ideal line, returns `[0, 0, 0]ᵀ`.

<a id="point.point_to_xy"></a>

## point\_to\_xy

```python
def point_to_xy[F: Real | Complex](point: FinitePoint[F]) -> tuple[Expr, Expr]
```

([source](../src/lib/point.py#L62))

Computes the Euclidean coordinates of a projective point as an `(x, y)` tuple.

The coordinates are real for real points.

<a id="point.direction_to_xy"></a>

#### direction\_to\_xy

```python
def direction_to_xy(direction: Direction) -> tuple[Expr, Expr]
```

([source](../src/lib/point.py#L74))

Returns the components of a 2D direction vector or an ideal point.

Raises `ValueError` if the third coordinate is provably non-zero.

<a id="point.point_to_vec3"></a>

## point\_to\_vec3

```python
def point_to_vec3[F: Real | Complex](
    point: Point[F] | MatrixExpr,
) -> PointVector[F] | MatrixExpr
```

([source](../src/lib/point.py#L92))

Computes the homogeneous coordinates of a projective point.

Returns 3D column vectors as they are, without copying, and transposes 3D row
vectors to columns.

<a id="point.centroid"></a>

#### centroid

```python
def centroid(*points: FinitePoint[Complex]) -> Matrix
```

([source](../src/lib/point.py#L114))

Computes the centroid of a set of points.

Returns the point's coordinates as a 2D column vector, which is real for real
points.

<a id="point.perpendicular_foot"></a>

## perpendicular\_foot

```python
def perpendicular_foot[F: Real | Complex](
    point: Point[F], line: Line[F]
) -> PointVector[F]
```

([source](../src/lib/point.py#L132))

Computes the foot of the perpendicular through a point to a line.

Special cases:
- Returns the line's ideal point if `point` is ideal, or if `line` is
  [isotropic](#line.is_isotropic_line).
- Returns `[0, 0, 0]ᵀ` if the foot is undefined: for the ideal line, for the ideal
  point in the line's normal direction, and for a point on an isotropic line.

*Formula*: <https://en.wikipedia.org/wiki/Distance_from_a_point_to_a_line>

<a id="line"></a>

# line

<a id="line.horizontal_line"></a>

## horizontal\_line

```python
def horizontal_line[F: Real | Complex](y: F) -> Line[F]
```

([source](../src/lib/line.py#L20))

Constructs a horizontal line with the given y-coordinate.

<a id="line.vertical_line"></a>

## vertical\_line

```python
def vertical_line[F: Real | Complex](x: F) -> Line[F]
```

([source](../src/lib/line.py#L25))

Constructs a vertical line with the given x-coordinate.

<a id="line.line_between"></a>

## line\_between

```python
def line_between[F: Real | Complex](point1: Point[F], point2: Point[F]) -> Line[F]
```

([source](../src/lib/line.py#L30))

Connects two projective points with a line.

<a id="line.parallel_line"></a>

## parallel\_line

```python
def parallel_line[F: Real | Complex](
    with_line: Line[F], through_point: FinitePoint[F]
) -> Line[F]
```

([source](../src/lib/line.py#L38))

Constructs a line through a point parallel to a line.

To shift a line by a given distance instead, use [offset_line](#line.offset_line).

<a id="line.offset_line"></a>

#### offset\_line

```python
def offset_line(line: Line, distance: Real) -> Line
```

([source](../src/lib/line.py#L51))

Shifts a line by the given distance in the direction of its normal vector.

The normal vector is the one returned by [line_normal](#line.line_normal) by
default. Negative distances shift the line in the opposite direction. The ideal line
is left unchanged.

To construct a parallel line through a given point instead, use
[parallel_line](#line.parallel_line).

<a id="line.perpendicular_line"></a>

## perpendicular\_line

```python
def perpendicular_line[F: Real | Complex](
    to_line: Line[F], through_point: FinitePoint[F]
) -> Line[F]
```

([source](../src/lib/line.py#L65))

Constructs a line through a point perpendicular to a line.

<a id="line.line_through_point"></a>

#### line\_through\_point

```python
def line_through_point(
    point: FinitePoint,
    *,
    direction: Direction | None = None,
    normal: Direction | None = None,
) -> Line
```

([source](../src/lib/line.py#L75))

Constructs a line through a point with the given direction or normal vector.

The direction can be specified as
- a 2D direction vector: `direction=(dx, dy)`
- an ideal point on the line: `direction=(dx, dy, 0)`
- a 2D normal vector: `normal=(nx, ny)`
- an ideal point on the perpendicular line: `normal=(nx, ny, 0)`

Special cases:
- returns `[0, 0, 0]ᵀ` for a zero direction or normal vector
- raises a `ValueError` unless exactly one of `direction` and `normal` is given, or
  if the given vector has wrong shape

*Identities*:
- [line_normal](#line.line_normal)(line_through_point(p, normal=(x, y))) =
  [x, y, 0]ᵀ

<a id="line.angle_bisector"></a>

#### angle\_bisector

```python
def angle_bisector(line1: Line, line2: Line) -> Line
```

([source](../src/lib/line.py#L108))

Constructs the angle bisector of two lines.

Chooses the bisector whose points substituted into the lines' equations have the
same sign. Negate one of the lines to get the other angle bisector.

Special cases:
- AngleBisector(parallel finite lines, opposite direction) = center line
- AngleBisector(coincident finite lines, same direction) = `[0, 0, 0]ᵀ`
- AngleBisector(other parallel finite lines, same direction) = ideal line
- AngleBisector(ideal line, ideal line) = `[0, 0, 0]ᵀ`
- AngleBisector(ideal line, finite line) = ideal line

*Formula*:
[research/construction/angle_bisector.py](../src/research/construction/angle_bisector.py)

<a id="line.perpendicular_bisector"></a>

## perpendicular\_bisector

```python
def perpendicular_bisector[F: Real | Complex](
    point1: FinitePoint[F], point2: FinitePoint[F]
) -> Line[F]
```

([source](../src/lib/line.py#L129))

Constructs the perpendicular bisector of two points.

<a id="line.line_normal"></a>

#### line\_normal

```python
def line_normal(line: Line | MatrixExpr, *, toward: Point | None = None) -> PointVector
```

([source](../src/lib/line.py#L139))

Returns the normal vector of a line, represented as an ideal point.

By default, it points to the [positive side](#distance.point_line_distance) of the
line. If a `toward` point is given, the normal is flipped when `line · toward < 0`.
For finite points `(x, y)` or `[x, y, z]ᵀ` with `z > 0`, it thus points toward the
half-plane containing the point.

Special cases:
- `[0, 0, 0]ᵀ` for the ideal line, or if `toward` lies on the line

*Identities*:
- line · line_normal(line) > 0 — for finite real lines
- line_normal([line_through_point](#line.line_through_point)(p, normal=(x, y))) =
  [x, y, 0]ᵀ

<a id="line.are_parallel"></a>

#### are\_parallel

```python
def are_parallel(line1: Line[Complex], line2: Line[Complex]) -> bool | None
```

([source](../src/lib/line.py#L167))

Tells whether line1 and line2 are parallel.

Returns `True` if they are parallel, `False` if not, `None` if undecidable.
Considers the ideal line parallel to everything.

<a id="line.are_perpendicular"></a>

#### are\_perpendicular

```python
def are_perpendicular(line1: Line[Complex], line2: Line[Complex]) -> bool | None
```

([source](../src/lib/line.py#L178))

Tells whether line1 and line2 are perpendicular.

Returns `True` if they are perpendicular, `False` if not, `None` if undecidable.
Considers the ideal line perpendicular to everything.

<a id="line.is_isotropic_line"></a>

#### is\_isotropic\_line

```python
def is_isotropic_line(line: Line[Complex]) -> bool | None
```

([source](../src/lib/line.py#L189))

Tells whether a line is isotropic, i.e. a finite line through a
[circular point](#point.CIRCULAR_POINTS).

A line `ax + by + c = 0` is isotropic if `a² + b² = 0` and `(a, b) ≠ (0, 0)`, i.e.
its slope is `±i`. Its normal vector is also its direction, so it's perpendicular to
itself. The ideal line goes through both circular points, but isn't isotropic.

Returns `True` if the line is isotropic, `False` if not, `None` if undecidable.

*Definition*: <https://mathworld.wolfram.com/IsotropicLine.html>

<a id="line.ZERO_LINE"></a>

#### ZERO\_LINE

The zero vector `(0 : 0 : 0)`. It doesn't represent any line. Functions
return it when the resulting line is undefined.

<a id="line.IDEAL_LINE"></a>

#### IDEAL\_LINE

The projective line at infinity.

<a id="line.X_AXIS"></a>

#### X\_AXIS

The horizontal line at y=0. Substituting a point at y>0 to the line's
equation will evaluate to a positive value.

<a id="line.Y_AXIS"></a>

#### Y\_AXIS

The vertical line at x=0. Substituting a point at x<0 to the line's equation
will evaluate to a positive value.

<a id="polygon"></a>

# polygon

<a id="polygon.signed_area"></a>

#### signed\_area

```python
def signed_area(*points: FinitePoint[Complex]) -> Expr
```

([source](../src/lib/polygon.py#L11))

Computes the signed area of the polygon with the given vertices.

The area is positive if the vertices are in counterclockwise order, and negative if
they are in clockwise order. For a self-intersecting polygon, it is the sum of the
signed areas of its loops. It is zero for fewer than three points.

*Formula*: <https://en.wikipedia.org/wiki/Shoelace_formula>

<a id="triangle"></a>

# triangle

<a id="triangle.circumcircle"></a>

## circumcircle

```python
def circumcircle[F: Real | Complex](
    point1: Point[F], point2: Point[F], point3: Point[F]
) -> Conic[F]
```

([source](../src/lib/triangle.py#L12))

Computes the circle through three points.

If the points are in counterclockwise order, the sign of the matrix matches
`circle()`: the conic's value at the center is non-negative. In clockwise order, the
matrix is negated.

Special cases:
- If the points are collinear, the result is the union of their common line and the
  ideal line.
- If exactly one point is ideal, the result is the union of the line through the two
  finite points and the ideal line.
- If two points coincide, or at least two points are ideal, the result is a zero
  matrix.

*Definition*: <https://en.wikipedia.org/wiki/Circumcircle><br>
*Formula*:
[research/construction/circumcircle.py](../src/research/construction/circumcircle.py)

<a id="triangle.circumcenter"></a>

## circumcenter

```python
def circumcenter[F: Real | Complex](
    point1: Point[F], point2: Point[F], point3: Point[F]
) -> PointVector[F]
```

([source](../src/lib/triangle.py#L52))

Computes the center of the circle through three points.

Returns the center as a homogeneous 3D column vector.

Special cases:
- If the points are collinear, the result is the ideal point perpendicular to their
  common line.
- If exactly one point is ideal, the result is the ideal point perpendicular to the
  line through the two finite points.
- If two points coincide, or at least two points are ideal, the result is a zero
  vector.

*Definition*: <https://en.wikipedia.org/wiki/Circumcircle><br>
*Formula*:
[research/construction/circumcircle.py](../src/research/construction/circumcircle.py)

<a id="triangle.steiner_ellipse"></a>

## steiner\_ellipse

```python
def steiner_ellipse[F: Real | Complex](
    point1: FinitePoint[F], point2: FinitePoint[F], point3: FinitePoint[F]
) -> Conic[F]
```

([source](../src/lib/triangle.py#L89))

Constructs the Steiner circumellipse for the given points.

The ellipse goes through the three points and is centered at the triangle's
centroid.

*Definition*: <https://en.wikipedia.org/wiki/Steiner_ellipse><br>
*Formula*:
[research/construction/steiner_ellipse.py](../src/research/construction/steiner_ellipse.py)

<a id="triangle.steiner_inellipse"></a>

## steiner\_inellipse

```python
def steiner_inellipse[F: Real | Complex](
    point1: FinitePoint[F], point2: FinitePoint[F], point3: FinitePoint[F]
) -> Conic[F]
```

([source](../src/lib/triangle.py#L128))

Computes the Steiner inellipse for the given points.

The ellipse is centered at the triangle's centroid, and is tangent to the triangle's
sides at their midpoints.

*Definition*: <https://en.wikipedia.org/wiki/Steiner_inellipse><br>
*Formula*:
[research/construction/steiner_ellipse.py](../src/research/construction/steiner_ellipse.py)

<a id="conic"></a>

# conic

<a id="conic.conic_from_poly"></a>

#### conic\_from\_poly

```python
def conic_from_poly(
    poly: Expr | Poly, *, x: Symbol = abc.x, y: Symbol = abc.y
) -> Conic[Complex]
```

([source](../src/lib/conic.py#L45))

Constructs a conic matrix from a two-variable quadratic polynomial.

Returns a real conic for a polynomial with real coefficients.

Input: `ax² + bxy + cy² + dx + ey + f`

Output:
```
⎡a    b/2  d/2⎤
⎢b/2  c    e/2⎥
⎣d/2  e/2  f  ⎦
```

<a id="conic.conic_through_points"></a>

## conic\_through\_points

```python
def conic_through_points[F: Real | Complex](
    p1: Point[F], p2: Point[F], p3: Point[F], p4: Point[F], p5: Point[F]
) -> Conic[F]
```

([source](../src/lib/conic.py#L74))

Computes the conic that goes through the given points.

Returns the conic matrix, or a zero matrix if the result is ambiguous. The result is
unique if no 2 points coincide and no 4 points are collinear. The result is
non-degenerate if no 3 points are collinear.

*Algorithm*: Jürgen Richter-Gebert, Perspectives on Projective Geometry, section
10.1

<a id="conic.conics_from_points_and_tangent"></a>

#### conics\_from\_points\_and\_tangent

```python
def conics_from_points_and_tangent(
    p1: Point, p2: Point, p3: Point, p4: Point, tangent: Line
) -> tuple[Conic[Complex], Conic[Complex]]
```

([source](../src/lib/conic.py#L104))

Computes the two conics that go through four points and touch a line.

For the ideal line as the tangent, the simpler
[parabolas_through_points](#parabola.parabolas_through_points) may be used.

Result for real, distinct points and a real tangent `t`. The diagonal points are
where the line through two of the points meets the line through the other two. The
sign is that of `(t·p₁)(t·p₂)(t·p₃)(t·p₄)·[p₁ p₂ p₃][p₁ p₂ p₄][p₁ p₃ p₄][p₂ p₃ p₄]`,
where `[pᵢ pⱼ pₖ]` is the determinant of three points.

| sign | position of points                  | result                       |
|------|-------------------------------------|------------------------------|
| +    | no diagonal point on `t`            | real non-degenerate conics   |
| +    | one diagonal point on `t`           | non-degenerate + line pair ¹ |
| +    | two diagonal points on `t`          | line pairs ¹                 |
| -    | any                                 | complex conjugate conics ²   |
| 0    | three collinear, no point on `t`    | 2x same line pair ³          |
| 0    | three collinear, one of them on `t` | 2x same line pair ³ ⁵        |
| 0    | three collinear, the fourth on `t`  | 2x same line pair ⁴          |
| 0    | one on `t`, no three collinear      | 2x same non-degenerate conic |
| 0    | two on `t`, any collinearity        | 2x same line pair ⁴ ⁵        |
| 0    | three on `t`                        | zero matrices                |
| 0    | four collinear                      | zero matrices                |

¹ Two lines, each through two of the points, meeting on `t`.<br>
² Non-degenerate.<br>
³ The line through the collinear points and one through the fourth point, meeting on
`t`.<br>
⁴ The line through the points off `t`, and `t`.<br>
⁵ Depending on the order of the points, one of the conics may be a zero matrix.

Two coincident points or a zero tangent result in zero matrices.

*Formula*:
[research/construction/conics_from_points_and_tangent.py](../src/research/construction/conics_from_points_and_tangent.py)

<a id="conic.conic_from_focus_and_directrix"></a>

## conic\_from\_focus\_and\_directrix

```python
def conic_from_focus_and_directrix[F: Real | Complex](
    focus: FinitePoint, directrix: Line, eccentricity: F
) -> Conic[F]
```

([source](../src/lib/conic.py#L169))

Constructs a conic from its focus, directrix and eccentricity.

The result is never a circle, because the parameters can't determine its radius: all
concentric circles share the same focus (their center), directrix (the ideal line)
and eccentricity (0).

Negating `eccentricity` gives the same conic, so the table lists only non-negative
real, imaginary and infinite eccentricities. Other complex eccentricities yield
complex conic matrices.

Result by directrix, focus and eccentricity:

| directrix | focus       | ecc.      | result                           |
|-----------|-------------|-----------|----------------------------------|
| ideal     | any         | 0         | zero matrix                      |
| ideal     | any         | (0..∞)    | double ideal line                |
| ideal     | any         | imaginary | double ideal line                |
| finite    | ∈ directrix | [0..1)    | point conic at the focus         |
| finite    | ∈ directrix | imaginary | point conic at the focus         |
| finite    | ∈ directrix | 1         | double line ⟂ directrix at focus |
| finite    | ∈ directrix | (1..∞)    | crossing lines through focus ¹   |
| finite    | ∉ directrix | 0         | point conic at the focus         |
| finite    | ∉ directrix | (0..1)    | ellipse (not a circle)           |
| finite    | ∉ directrix | imaginary | imaginary ellipse (not a circle) |
| finite    | ∉ directrix | 1         | parabola                         |
| finite    | ∉ directrix | (1..∞)    | hyperbola ²                      |
| any       | any         | ∞         | invalid (`zoo` / `nan` elements) |

¹ Symmetric to the directrix, at angle `atan(√(eccentricity²-1))` from its normal;
  perpendicular to each other if `eccentricity = √2`.<br>
² Rectangular if `eccentricity = √2`.

The focus must be a finite point. An ideal focus yields a matrix with `zoo` or `nan`
elements.

*Formula*:
[research/construction/conic_from_focus_and_directrix.py](../src/research/construction/conic_from_focus_and_directrix.py)

<a id="conic.eccentricity"></a>

#### eccentricity

```python
def eccentricity(conic: Conic) -> Expr
```

([source](../src/lib/conic.py#L218))

Computes the eccentricity of a conic section.

The eccentricity is the constant ratio of a conic point's distance from a focus and
from the corresponding directrix. See
[conic_from_focus_and_directrix](#conic.conic_from_focus_and_directrix).

Return value by conic type:

| conic                           | eccentricity              |
|---------------------------------|---------------------------|
| circle, imaginary circle        | 0                         |
| other real ellipse              | (0..1)                    |
| other imaginary ellipse         | negative imaginary ¹      |
| parabola                        | 1                         |
| hyperbola                       | (1..∞), √2 if rectangular |
| finite point conic              | [0..1) ²                  |
| ideal point conic               | 1 ³                       |
| parallel line pair, double line | 1 ³                       |
| crossing line pair              | (1..∞), two values ⁴      |
| conic containing the ideal line | `nan`                     |
| zero matrix                     | `nan`                     |

¹ The conic equation only contains eccentricity², so the sign of an imaginary
  eccentricity is a convention. The negative sign makes the identities below hold
  for imaginary ellipses too.<br>
² A point conic created by
  [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(ellipse) has the same
  eccentricity as the ellipse. It's 0 for zero-radius circles.<br>
³ Like parabolas, these conics have a zero discriminant. As `ε → 0`, the parabolas
  `y² = εx + k` approach parallel lines if `k > 0`, a double line if `k = 0`, and an
  ideal point conic if `k < 0`. See
  [ConicNormFactor](#conic_direction.ConicNormFactor).<br>
⁴ One for each angle bisector, i.e. (generalized) focal axis. Evaluate
  `(eccentricity(conic), eccentricity(-conic))` to get both. Both are `√2` for
  perpendicular lines.

*Identities*:
- eccentricity = [linear_eccentricity](#central_conic.linear_eccentricity) /
  [primary_radius](#central_conic.primary_radius) — for non-degenerate central
  conics
- eccentricity = [latus_rectum](#conic.latus_rectum) / (2 ·
  [focal_parameter](#conic.focal_parameter)) — for non-circular, non-degenerate
  conics
- eccentricity = 1 /
  cos([asymptote_focal_axis_angle](#hyperbola.asymptote_focal_axis_angle)) — for
  hyperbolas
- eccentricity = [primary_radius](#central_conic.primary_radius) /
  [center_directrix_distance](#central_conic.center_directrix_distance) — for
  non-degenerate central conics
- eccentricity² = 1 - [focal_eigenvalue](#conic_direction.focal_eigenvalue) /
  [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)

*Formula*:
<https://en.wikipedia.org/wiki/Conic_section#Eccentricity_in_terms_of_coefficients><br>
*Own research*:
[research/conic_properties/focus_directrix_eccentricity.py](../src/research/conic_properties/focus_directrix_eccentricity.py)

<a id="conic.focal_parameter"></a>

#### focal\_parameter

```python
def focal_parameter(conic: Conic) -> Expr
```

([source](../src/lib/conic.py#L283))

Computes the signed distance from a conic's focus to the corresponding directrix.

For symbolic parabolas,
[parabola_focal_parameter](#parabola.parabola_focal_parameter) yields a simpler,
branch-free expression.

Return value by conic type:

| conic                              | focal parameter |
|------------------------------------|-----------------|
| ellipse, parabola                  | positive real   |
| hyperbola                          | negative real   |
| circle, imaginary circle           | `zoo` ¹         |
| other imaginary ellipse            | negative real ² |
| zero-radius circle                 | `nan`           |
| conic containing the ideal line    | `nan`           |
| other degenerate conic             | 0               |

¹ The directrix is the ideal line.<br>
² The focus and the directrix are real, but lie on opposite sides of the center.

*Sign*: `CD - CF`, where `C` is the center, `F` the focus and `D` the directrix. The
distances are signed, positive towards the focus. Positive for parabolas.

*Identities*:
- focal_parameter = [latus_rectum](#conic.latus_rectum) / (2 ·
  [eccentricity](#conic.eccentricity)) — for non-circular conics
- focal_parameter = [secondary_radius](#central_conic.secondary_radius)² /
  [linear_eccentricity](#central_conic.linear_eccentricity) — for non-degenerate
  central conics
- focal_parameter = 2 · [focal_length](#conic.focal_length) — for parabolas
- focal_parameter =
  [center_directrix_distance](#central_conic.center_directrix_distance) -
  [linear_eccentricity](#central_conic.linear_eccentricity) — for non-degenerate
  central conics

*Formula*:
[research/conic_properties/focal_parameter.py](../src/research/conic_properties/focal_parameter.py)

<a id="conic.focal_length"></a>

#### focal\_length

```python
def focal_length(conic: Conic) -> Expr
```

([source](../src/lib/conic.py#L335))

Computes the signed distance from a conic's focus to the nearest vertex. Also
known as the periapsis distance.

For symbolic parabolas, [parabola_focal_length](#parabola.parabola_focal_length)
yields a simpler, branch-free expression.

Return value by conic type:

| conic                               | focal length                    |
|-------------------------------------|---------------------------------|
| circle                              | radius                          |
| other ellipse, parabola             | positive real                   |
| hyperbola                           | negative real                   |
| imaginary circle                    | imaginary radius ¹, `Im > 0` ²  |
| other imaginary ellipse             | complex, `Re < 0`, `Im > 0` ²   |
| conic containing the ideal line     | `nan`                           |
| other degenerate conic              | 0                               |

¹ Equals the [primary radius](#central_conic.primary_radius).<br>
² The offset of one of the two complex conjugate vertices from the focus, along the
  focal axis.

*Sign*: `CV - CF`, where `C` is the center, `F` the focus and `V` the nearest
vertex. The distances are signed, positive towards the focus. Positive for
parabolas.

*Identities*:
- focal_length = [focal_parameter](#conic.focal_parameter) ·
  [eccentricity](#conic.eccentricity) / ([eccentricity](#conic.eccentricity) + 1) —
  for non-circular conics
- focal_length = [primary_radius](#central_conic.primary_radius) -
  [linear_eccentricity](#central_conic.linear_eccentricity) — for non-degenerate
  central conics
- focal_length = [focal_parameter](#conic.focal_parameter) / 2 — for parabolas

*Formula*:
[research/conic_properties/focal_length.py](../src/research/conic_properties/focal_length.py)

<a id="conic.latus_rectum"></a>

#### latus\_rectum

```python
def latus_rectum(conic: Conic) -> Expr
```

([source](../src/lib/conic.py#L383))

Computes the length of the chord through a focus, parallel to the directrix.

For symbolic parabolas, [parabola_latus_rectum](#parabola.parabola_latus_rectum)
yields a simpler, branch-free expression.

Return value by conic type:

| conic                         | latus rectum                   |
|-------------------------------|--------------------------------|
| other ellipse                 | positive real                  |
| hyperbola                     | negative real ¹                |
| other imaginary ellipse       | positive imaginary             |
| parabola                      | = 2·focal parameter            |
| circle, imaginary circle      | = diameter                     |
| point conic, finite line pair | 0                              |
| any line ∪ ideal line         | `nan`                          |
| zero matrix                   | `nan`                          |

¹ Negative like the hyperbola's [focal parameter](#conic.focal_parameter), so that
  the identities below hold for all non-circular conics.

*Identities*:
- latus_rectum = 2 · [focal_parameter](#conic.focal_parameter) ·
  [eccentricity](#conic.eccentricity) — for non-circular conics
- latus_rectum = 2 · [secondary_radius](#central_conic.secondary_radius)² /
  [primary_radius](#central_conic.primary_radius) — for non-degenerate central
  conics

*Formula*:
[research/conic_properties/latus_rectum.py](../src/research/conic_properties/latus_rectum.py)

<a id="conic.focal_axis"></a>

#### focal\_axis

```python
def focal_axis(conic: Conic) -> Line
```

([source](../src/lib/conic.py#L420))

Returns the axis of symmetry going through conic's focus point(s).

Properties:
- Returns `[0, 0, 0]ᵀ` for circles and
  [circular conics](#conic_classes.is_circular).
- Point conics constructed by
  [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(ellipse) preserve the
  focal axis of the original real or imaginary ellipse.
- Line pair conics constructed by
  [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(hyperbola) have no
  such property.
- For crossing lines `l₁` and `l₂`, the focal axis of
  [line_pair_conic](#degenerate_conic.line_pair_conic)(l₁, l₂) and
  [angle_bisector](#line.angle_bisector)(l₁, l₂) coincide.
- The focal axis of parallel line pairs is their center line; that of double lines
  is the line itself.

<a id="conic.conjugate_axis"></a>

#### conjugate\_axis

```python
def conjugate_axis(conic: Conic) -> Line
```

([source](../src/lib/conic.py#L442))

Returns the axis of symmetry through the conic's
[generalized center point](#conic.projective_conic_center), perpendicular to the
focal axis.

It's the [polar line](#conic.polar_line) of the ideal point representing the
[focal axis direction](#conic_direction.focal_axis_direction).

Result by conic type:

| conic                              | result                           |
|------------------------------------|----------------------------------|
| real/imaginary ellipse, not circle | through the center, ⊥ focal axis |
| hyperbola                          | through the center, ⊥ focal axis |
| parabola                           | ideal line                       |
| real/imaginary/zero-radius circle  | `[0, 0, 0]ᵀ`                     |
| other finite point conic ¹         | through the point, ⊥ focal axis  |
| crossing lines                     | angle bisector ²                 |
| other degenerate conic             | `[0, 0, 0]ᵀ`                     |

¹ Point conics constructed by
[shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(ellipse) preserve the
conjugate axis of the original real or imaginary ellipse.<br>
² [angle_bisector](#line.angle_bisector)(l₁, -l₂) for
[line_pair_conic](#degenerate_conic.line_pair_conic)(l₁, l₂). The
[focal axis](#conic.focal_axis) is the other angle bisector.

<a id="conic.directrix_pair_conic"></a>

#### directrix\_pair\_conic

```python
def directrix_pair_conic(conic: Conic) -> Conic
```

([source](../src/lib/conic.py#L472))

Computes the line pair conic formed by the directrices of a conic.

For non-degenerate conics, each directrix is the [polar](#conic.polar_line) of its
focus. By
[Plücker's definition](https://en.wikipedia.org/wiki/Focus_(geometry)#Generalizations),
the foci are where the tangents through the
[circular points](#point.CIRCULAR_POINTS) meet, so a circle's center is a double
focus. A parabola's second focus is its ideal point, as a limiting case. Both points
have the ideal line as their polar.

Result by conic type:

| conic                                        | result                 |
|----------------------------------------------|------------------------|
| real/imaginary ellipse, not circle           | two real directrices   |
| hyperbola                                    | two real directrices   |
| parabola                                     | directrix ∪ ideal line |
| non-circular finite point conic              | 2x conjugate axis      |
| crossing lines                               | 2x conjugate axis      |
| circle, imaginary circle                     | 2x ideal line          |
| parallel lines                               | 2x ideal line          |
| ideal point conic                            | 2x ideal line          |
| finite ∪ ideal line                          | 2x ideal line          |
| zero-radius circle, double line, zero matrix | zero matrix            |

*Research*:
[research/conic_properties/directrix_pair_conic.py](../src/research/conic_properties/directrix_pair_conic.py)

<a id="conic.directrices"></a>

#### directrices

```python
def directrices(conic: Conic) -> tuple[Line | MatrixExpr, Line | MatrixExpr]
```

([source](../src/lib/conic.py#L504))

Computes the directrices of a conic.

For central conics, the `n`th directrix belongs to the `n`th focus returned by
[central_conic_foci](#central_conic.central_conic_foci), so the first directrix
belongs to the focus in the
[focal axis direction](#conic_direction.focal_axis_direction) from the center. For
non-degenerate conics, each directrix is its focus's [polar line](#conic.polar_line)
up to scale.

A parabola's directrices are its [directrix](#parabola.parabola_directrix) and the
ideal line, the polar of its ideal point. Use
[parabola_directrix](#parabola.parabola_directrix) for the finite directrix alone.

Result by conic type:

| conic                                    | result                              |
|------------------------------------------|-------------------------------------|
| hyperbola, ellipse (not circle)          | two real directrices in focus order |
| imaginary ellipse (not circle)           | two real directrices in focus order |
| parabola                                 | directrix, ideal line in any order  |
| circle, imaginary circle                 | 2x ideal line                       |
| zero-radius circle                       | 2x `[0, 0, 0]ᵀ`                     |
| other finite point conic, crossing lines | 2x conjugate axis                   |
| parallel lines, ideal point conic        | 2x ideal line                       |
| finite ∪ ideal line                      | 2x ideal line                       |
| double line, zero matrix                 | 2x `[0, 0, 0]ᵀ`                     |

For symbolic conics the lines may be unevaluated `MatrixExpr`s, like for
[split_to_lines](#degenerate_conic.split_to_lines). For central conics,
[central_conic_directrices](#central_conic.central_conic_directrices) always returns
explicit matrices.

*Sign*: each directrix's [normal vector](#line.line_normal) points in the direction
from its focus to the center. Hence an ellipse lies on the
[positive side](#distance.point_line_distance) of both directrices, each hyperbola
branch on the negative side of its own directrix, and a parabola on the positive
side of its directrix, like for [parabola_directrix](#parabola.parabola_directrix).
The orientation of ideal lines and coinciding directrices is unspecified.

*Identities* for all central conics:
- [point_line_distance](#distance.point_line_distance)(center, directrixᵢ) =
  [center_directrix_distance](#central_conic.center_directrix_distance)(conic)
- [point_line_distance](#distance.point_line_distance)(focusᵢ, directrixᵢ) =
  [focal_parameter](#conic.focal_parameter)(conic)

*Algorithm*: splits [directrix_pair_conic](#conic.directrix_pair_conic) like
[split_to_lines](#degenerate_conic.split_to_lines), but chooses the sign of the
lines' intersection point to put them in the order above, then orients them. Like
there, the only branches are the pivot selections.

*Formula*:
[research/conic_properties/directrix_pair_conic.py](../src/research/conic_properties/directrix_pair_conic.py)

<a id="conic.ideal_points"></a>

#### ideal\_points

```python
def ideal_points(
    conic: Conic[Complex],
) -> tuple[PointVector[Complex] | MatrixExpr, PointVector[Complex] | MatrixExpr]
```

([source](../src/lib/conic.py#L585))

Computes the ideal points on a conic section.

Result by conic type:

| conic                                        | result                    |
|----------------------------------------------|---------------------------|
| [circular conic](#conic_classes.is_circular) | `CIRCULAR_POINTS` ¹       |
| real/imaginary ellipse, finite point conic   | complex conjugate pair    |
| hyperbola                                    | asymptote directions      |
| parabola                                     | 2x axis direction         |
| crossing finite line pair                    | the lines' ideal points   |
| parallel or coinciding finite lines          | 2x the lines' ideal point |
| ideal point conic                            | 2x the point              |
| conic containing the ideal line              | 2x `[0, 0, 0]ᵀ`           |

¹ Up to scale, see [CIRCULAR_POINTS](#point.CIRCULAR_POINTS).

May return unevaluated `MatrixExpr`s for symbolic conics.

The computation is based on intersecting the conic with the ideal line, i.e. solving
the homogeneous quadratic equation `[x, y, 0]·C·[x, y, 0]ᵀ = 0`. The sign of
`b² - a·c`, a quarter of its discriminant, tells whether the points are real or
complex, and whether they coincide.

An alternative formula for non-degenerate central conics is
`[r₁·cos(α) ∓ 𝑖·r₂·sin(α), r₁·sin(α) ± 𝑖·r₂·cos(α), 0]ᵀ`, where `α` is the angle
between the focal axis and the x-axis, and `r₁` and `r₂` are the conic radii. Note
that `r₂` is imaginary in case of hyperbolas.

*Research*:
[research/conic_properties/ideal_points.py](../src/research/conic_properties/ideal_points.py)

<a id="conic.projective_conic_center"></a>

## projective\_conic\_center

```python
def projective_conic_center[F: Real | Complex](conic: Conic[F]) -> PointVector[F]
```

([source](../src/lib/conic.py#L626))

Computes the generalized projective center of a conic.

It's equivalent to [conic_center](#central_conic.conic_center) (returns a finite
point) for
- real and imaginary ellipses
- hyperbolas
- conics consisting of a single finite (Euclidean) point
- crossing finite line pairs

For parabolas returns the ideal point on it
([proof](../src/research/conic_properties/parabola_center.py))

For other line pair conics and ideal point conics returns `[0, 0, 0]ᵀ`.

<a id="conic.pole_point"></a>

## pole\_point

```python
def pole_point[F: Real | Complex](
    conic: Conic[F], polar_line: Line[F]
) -> PointVector[F]
```

([source](../src/lib/conic.py#L644))

Computes the pole point of a conic with respect to the given polar line.

If the conic is degenerate, i.e. it factors into `l₁` and `l₂` real or complex
conjugate lines, the pole is
- `[0, 0, 0]ᵀ` if `l₁`, `l₂`, and `polar_line` are concurrent;
- the intersection of `l₁` and `l₂` otherwise.

See [polar_line](#conic.polar_line) for references and example pole/polar
relationships.

<a id="conic.polar_line"></a>

## polar\_line

```python
def polar_line[F: Real | Complex](
    conic: Conic[F], pole_point: Point[F] | MatrixExpr
) -> Line[F] | MatrixExpr
```

([source](../src/lib/conic.py#L666))

Computes the polar line of a conic for a given pole point.

Example pole/polar relationships:

| Pole                     | Polar                     |
|--------------------------|---------------------------|
| any point                | `conic * pole_point`      |
| any point on conic       | tangent through the point |
| hyperbola ideal point    | asymptote                 |
| center                   | ideal line                |
| any ideal point          | line through conic center |
| focus                    | directrix                 |
| any point on directrix   | line through focus        |
| ideal point on directrix | focal axis                |

References:
- https://en.wikipedia.org/wiki/Pole_and_polar#Calculating_the_pole_of_a_line
- Berndt Schwerdtfeger,
  [Invariants of curves of second order](https://berndt-schwerdtfeger.de/wp-content/uploads/pdf/c2.pdf),
  §3.5. Tangents and polars.

<a id="conic.tangent_pair_conic"></a>

## tangent\_pair\_conic

```python
def tangent_pair_conic[F: Real | Complex](conic: Conic[F], point: Point[F]) -> Conic[F]
```

([source](../src/lib/conic.py#L695))

Computes the line pair conic consisting of the two tangent lines of a conic
through a point.

The result is real for real inputs, even if the tangents are complex.

Unlike [tangents_through_point](#conic.tangents_through_point), it doesn't split the
line pair, so the result is always an explicit matrix.

Result by conic type and point position, for real inputs:

| conic                    | point        | result                         |
|--------------------------|--------------|--------------------------------|
| non-degenerate           | on the conic | double line: the tangent       |
| non-degenerate           | outside ¹    | line pair: the tangents        |
| non-degenerate           | inside ¹     | complex conjugate lines        |
| line pair, point conic   | singular ²   | zero matrix                    |
| line pair, point conic   | other        | double line via singular point |
| double line, zero matrix | any          | zero matrix                    |

¹ See [is_outside](#incidence.is_outside) and [is_inside](#incidence.is_inside).
  Every real point is inside an imaginary ellipse.<br>
² Points `p` with `C·p = 0`. See [extract_point](#degenerate_conic.extract_point).

*Formula*: `skew(p)ᵀ·adj(C)·skew(p)`

*Proof*:
1. A line `l` is tangent to `C` iff `lᵀ·adj(C)·l = 0`.
2. A point `q` is on a tangent through `p` iff the line through them,
   `p⨯q = skew(p)·q`, is tangent.
3. Substituting 2 into 1: `qᵀ·skew(p)ᵀ·adj(C)·skew(p)·q = 0`.

<a id="conic.tangents_through_point"></a>

#### tangents\_through\_point

```python
def tangents_through_point(
    conic: Conic[Complex], point: Point[Complex]
) -> tuple[Line[Complex] | MatrixExpr, Line[Complex] | MatrixExpr]
```

([source](../src/lib/conic.py#L731))

Computes the two tangent lines of a conic through a point.

They touch the conic where the point's [polar line](#conic.polar_line) intersects
it.

Result by conic type and point position, for real inputs:

| conic                    | point        | result                         |
|--------------------------|--------------|--------------------------------|
| non-degenerate           | on the conic | the tangent, twice             |
| non-degenerate           | outside ¹    | the two tangents               |
| non-degenerate           | inside ¹     | complex conjugate lines        |
| line pair, point conic   | singular ²   | `[0, 0, 0]ᵀ`, twice            |
| line pair, point conic   | other        | line via singular point, twice |
| double line, zero matrix | any          | `[0, 0, 0]ᵀ`, twice            |

¹ See [is_outside](#incidence.is_outside) and [is_inside](#incidence.is_inside).
  Every real point is inside an imaginary ellipse.<br>
² Points `p` with `C·p = 0`. See [extract_point](#degenerate_conic.extract_point).

The lines may be unevaluated `MatrixExpr`s for symbolic inputs.

*Algorithm*: the dual of [conic_x_line](#intersection.conic_x_line).

<a id="conic_classes"></a>

# conic\_classes

<a id="conic_classes.is_degenerate"></a>

#### is\_degenerate

```python
def is_degenerate(
    conic: Conic[Complex], *, simplifier: Simplifier = lambda expr: expr
) -> bool | None
```

([source](../src/lib/conic_classes.py#L12))

Tells whether the conic is degenerate.

Degenerate conics consist of a single projective point or a pair of projective
lines. The zero matrix is also considered degenerate.

Takes an optional `simplifier` callback that simplifies the conic matrix determinant
before it gets compared to zero. Returns `None` if the result is undecidable.

<a id="conic_classes.is_nondegenerate"></a>

#### is\_nondegenerate

```python
def is_nondegenerate(
    conic: Conic[Complex], *, simplifier: Simplifier = lambda expr: expr
) -> bool | None
```

([source](../src/lib/conic_classes.py#L28))

Tells whether the conic is non-degenerate.

Non-degenerate conics include real or imaginary ellipses, parabolas and hyperbolas.

Takes an optional `simplifier` callback that simplifies the conic matrix determinant
before it gets compared to zero. Returns `None` if the result is undecidable.

<a id="conic_classes.is_central_conic"></a>

#### is\_central\_conic

```python
def is_central_conic(
    conic: Conic[Complex], *, simplifier: Simplifier = lambda expr: expr
) -> bool | None
```

([source](../src/lib/conic_classes.py#L43))

Tells whether a conic has a finite center of symmetry.

The center may have complex coordinates if the conic's coefficients are complex.

Takes an optional `simplifier` callback that simplifies the central conicness
polynomial before it gets compared to zero. Returns `None` if the result is
undecidable.

<a id="conic_classes.is_finite_conic"></a>

#### is\_finite\_conic

```python
def is_finite_conic(
    conic: Conic[Complex], *, simplifier: Simplifier = factor
) -> bool | None
```

([source](../src/lib/conic_classes.py#L59))

Tells whether all points on the conic are finite.

Returns `False` if any coefficient is non-real.

Takes an optional `simplifier` callback that simplifies the finiteness polynomial
before it gets compared to zero. Returns `None` if the result is undecidable.

<a id="conic_classes.is_imaginary_ellipse"></a>

#### is\_imaginary\_ellipse

```python
def is_imaginary_ellipse(
    conic: Conic[Complex], *, simplifier: Simplifier = lambda expr: expr
) -> bool | None
```

([source](../src/lib/conic_classes.py#L76))

Tells whether the conic is an imaginary ellipse.

Imaginary ellipses have real center and focus points, but imaginary radii and
eccentricity. In addition, all solutions of their conic equations are points with
complex coordinates.

Returns `False` if any coefficient is non-real.

Takes an optional `simplifier` callback that simplifies the polynomials whose signs
decide the conic type. Returns `None` if the result is undecidable.

<a id="conic_classes.is_ellipse"></a>

#### is\_ellipse

```python
def is_ellipse(
    conic: Conic[Complex], *, simplifier: Simplifier = lambda expr: expr
) -> bool | None
```

([source](../src/lib/conic_classes.py#L97))

Tells whether the conic is an ellipse.

Returns `False` for [imaginary ellipses](#conic_classes.is_imaginary_ellipse) and
for conics with non-real coefficients.

Takes an optional `simplifier` callback that simplifies the polynomials whose signs
decide the conic type. Returns `None` if the result is undecidable.

<a id="conic_classes.is_circle"></a>

#### is\_circle

```python
def is_circle(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L120))

Tells whether the conic is a circle.

Returns `False` if any coefficient is non-real, unlike
[is_complex_circle](#conic_classes.is_complex_circle). Returns `None` if
undecidable.

<a id="conic_classes.is_complex_circle"></a>

#### is\_complex\_circle

```python
def is_complex_circle(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L138))

Tells whether the conic is a circle with real or complex coefficients.

Such conics are non-degenerate and go through the circular points `(1, ±i, 0)`. They
include the imaginary circles. Returns `None` if undecidable.

<a id="conic_classes.is_parabola"></a>

#### is\_parabola

```python
def is_parabola(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L147))

Tells whether the conic is a parabola.

Returns `False` if any coefficient is non-real, unlike
[is_complex_parabola](#conic_classes.is_complex_parabola). Returns `None` if
undecidable.

<a id="conic_classes.is_complex_parabola"></a>

#### is\_complex\_parabola

```python
def is_complex_parabola(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L157))

Tells whether the conic is a parabola with real or complex coefficients.

Such conics are non-degenerate and touch the ideal line. Returns `None` if
undecidable.

<a id="conic_classes.is_hyperbola"></a>

#### is\_hyperbola

```python
def is_hyperbola(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L166))

Tells whether the conic is a hyperbola.

Returns `False` if any coefficient is non-real. Returns `None` if undecidable.

<a id="conic_classes.is_rectangular_hyperbola"></a>

#### is\_rectangular\_hyperbola

```python
def is_rectangular_hyperbola(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L180))

Tells whether the conic is a rectangular hyperbola.

It's also called equilateral hyperbola or right hyperbola.

*Definition and properties*:
<https://mathworld.wolfram.com/RectangularHyperbola.html>

Returns `False` if any coefficient is non-real. Returns `None` if undecidable.

<a id="conic_classes.is_circular"></a>

#### is\_circular

```python
def is_circular(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L194))

Tells whether there is a single center point around which the conic is invariant
under all rotations.

Circles, imaginary circles, zero-radius circles have such circular symmetry. Double
ideal lines are not considered circular. The center may have complex coordinates if
the conic's coefficients are complex.

Returns `None` if undecidable.

<a id="conic_classes.is_line_pair"></a>

#### is\_line\_pair

```python
def is_line_pair(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L208))

Tells whether the conic is the union of two real projective lines.

A conic is a line pair, such as `x² - y² = 0`, iff it
- is degenerate,
- is not the zero matrix, and
- splits to two real lines.

The lines may coincide, be parallel, or include the ideal line.

Returns `False` if any coefficient is non-real. Returns `None` if undecidable.

<a id="conic_classes.is_double_line"></a>

#### is\_double\_line

```python
def is_double_line(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L237))

Tells whether the conic consists of two coincident real projective lines.

Returns `False` if any coefficient is non-real, unlike
[is_complex_double_line](#conic_classes.is_complex_double_line). Returns `None` if
undecidable.

<a id="conic_classes.is_complex_double_line"></a>

#### is\_complex\_double\_line

```python
def is_complex_double_line(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L247))

Tells whether the conic consists of two coincident real or complex projective
lines.

Returns `None` if undecidable.

<a id="conic_classes.is_point_conic"></a>

#### is\_point\_conic

```python
def is_point_conic(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L265))

Tells whether the conic consists of a single real projective point.

A conic is a point conic, such as `x² + y² = 0` or `y² + 1 = 0`, iff it
- is degenerate, and
- splits to two non-real complex conjugate lines.

The point is the lines' only real point, their intersection. It may be
[finite](#conic_classes.is_finite_point_conic) or
[ideal](#conic_classes.is_ideal_point_conic).

Returns `False` if any coefficient is non-real. Returns `None` if undecidable.

<a id="conic_classes.is_finite_point_conic"></a>

#### is\_finite\_point\_conic

```python
def is_finite_point_conic(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L298))

Tells whether the conic consists of a single finite (Euclidean) point.

Returns `False` if any coefficient is non-real. Returns `None` if undecidable.

<a id="conic_classes.is_ideal_point_conic"></a>

#### is\_ideal\_point\_conic

```python
def is_ideal_point_conic(conic: Conic[Complex]) -> bool | None
```

([source](../src/lib/conic_classes.py#L306))

Tells whether the conic consists of a single ideal point.

A conic is an ideal point conic, such as `y² + 1 = 0`, iff it
- is degenerate,
- has coinciding ideal points, and
- splits to two non-real complex conjugate lines.

Returns `False` if any coefficient is non-real. Returns `None` if undecidable.

<a id="degenerate_conic"></a>

# degenerate\_conic

<a id="degenerate_conic.ZERO_CONIC"></a>

#### ZERO\_CONIC

The zero matrix. Every point satisfies its equation.

<a id="degenerate_conic.DOUBLE_IDEAL_LINE"></a>

#### DOUBLE\_IDEAL\_LINE

The ideal line taken twice, with equation `z² = 0`.
It contains no finite points.

<a id="degenerate_conic.line_pair_conic"></a>

## line\_pair\_conic

```python
def line_pair_conic[F: Real | Complex](line1: Line[F], line2: Line[F]) -> Conic[F]
```

([source](../src/lib/degenerate_conic.py#L26))

Constructs a degenerate conic consisting of two lines.

Formula: `C = (l₁ l₂ᵀ + l₂ l₁ᵀ) / 2`

Derivation: a point `p` lies on line `l` iff `pᵀ l = lᵀ p = 0`, so it lies on the
line pair iff

    (pᵀ l₁)(l₂ᵀ p) = pᵀ (l₁ l₂ᵀ) p = 0

The matrix `M = l₁ l₂ᵀ` defines this quadratic form but is not symmetric. Since
`pᵀ M p` is a number, it equals its transpose `pᵀ Mᵀ p`. Averaging the two gives the
same quadratic form with the symmetric matrix `(M + Mᵀ) / 2`.

<a id="degenerate_conic.double_line_conic"></a>

## double\_line\_conic

```python
def double_line_conic[F: Real | Complex](line: Line[F]) -> Conic[F]
```

([source](../src/lib/degenerate_conic.py#L45))

Constructs a degenerate conic consisting of two coincident lines.

<a id="degenerate_conic.point_conic"></a>

#### point\_conic

```python
def point_conic(point: Point) -> Conic
```

([source](../src/lib/degenerate_conic.py#L52))

Constructs a conic that degenerates to a single point.

Let the point's homogeneous coordinates be `(x, y, z)` and let the variable point on
the conic be `v = (X, Y, Z)`. The conic is defined by the quadratic form
`vᵀ C v = 0`.

For a conic consisting of just the given point, the condition
`x : y : z = X : Y : Z` must hold. Such conics can be expressed by the equation

    λ₁(Y*z - Z*y)² + λ₂(Z*x - X*z)² + λ₃(X*y - Y*x)² = 0

where `λ₁`, `λ₂` and `λ₃` are either all positive or all negative. This function
returns the corresponding conic matrix for the choice `λ₁ = λ₂ = λ₃ = -1`.

An alternative way to construct the point conic is to take the tangent lines through
the point to an imaginary ellipse. The choice of the diag(-1, -1, -1) imaginary unit
circle yields the same conic matrix.

Hint: Use [extract_point](#degenerate_conic.extract_point) to recover the point from
the resulting conic.

<a id="degenerate_conic.split_to_lines"></a>

#### split\_to\_lines

```python
def split_to_lines(
    conic: Conic[Complex],
) -> tuple[Line[Complex] | PivotColumn, Line[Complex] | TransposedPivotRow]
```

([source](../src/lib/degenerate_conic.py#L78))

Splits a degenerate conic into two lines.

Special cases:
- For non-degenerate conics the result is unspecified.
- For point conics the lines are complex conjugates.
- Returns two `[0, 0, 0]ᵀ` vectors for the zero matrix.
- For symbolic conics the lines may be unevaluated `MatrixExpr`s, or explicit
  matrices with unevaluated elements such as `OuterProductRoot(...)[0, 0]`.
  Substitutions evaluate them once the result becomes decidable.

*Algorithm*: Jürgen Richter-Gebert, Perspectives on Projective Geometry, section
11.1

The conic is `C = l₁·l₂ᵀ + l₂·l₁ᵀ` for some lines `l₁` and `l₂` (see
[line_pair_conic](#degenerate_conic.line_pair_conic)). Let `q = l₁⨯l₂` be their
intersection point.

1. `C - skew(q) = 2·l₁·l₂ᵀ` and `C + skew(q) = 2·l₂·l₁ᵀ`, because
   `skew(l₁⨯l₂) = l₂·l₁ᵀ - l₁·l₂ᵀ` (see [skew_matrix](#matrix.skew_matrix)).
2. `adj(C) = -q·qᵀ` ([proof](../src/research/matrices/line_pair_adjugate.py)), so
   [outer_product_root](#matrix.outer_product_root) recovers `q` from `C` up to
   sign. The sign only swaps the lines. For point conics `q` is imaginary; for
   double lines it's zero.
3. `l₁·l₂ᵀ` has rank 1: its columns are multiples of `l₁` and its rows are multiples
   of `l₂`. [pivot_column_and_row](#matrix.pivot_column_and_row) takes the column
   and the row of a non-zero element.

<a id="degenerate_conic.extract_point"></a>

## extract\_point

```python
def extract_point[F: Real | Complex](
    degenerate_conic: Conic[F],
) -> PointVector[F] | PivotColumn
```

([source](../src/lib/degenerate_conic.py#L113))

Extracts the point from a point conic or the intersection of the lines from a
line pair conic.

This point is the conic's *singular point*: the point `p` for which `C·p = 0`, i.e.
whose [polar line](#conic.polar_line) is undefined. Non-degenerate conics have no
singular points, while every point of a double line is singular.

Special cases:
- Returns `[0, 0, 0]ᵀ` for double line pairs.
- Returns an unspecified 3D column vector if the conic is not degenerate.
- May return an unevaluated `MatrixExpr` for symbolic conics.

*Algorithm*:

Let the rows of the conic matrix be `r₁`, `r₂` and `r₃`. The point `p` is on the
conic iff `pᵀ C p = 0`, i.e. `p·(r₁·p, r₂·p, r₃·p) = 0`.

`p = r₁⨯r₂` is a solution, because `r₁·(r₁⨯r₂) = 0`, `r₂·(r₁⨯r₂) = 0` and
`r₃·(r₁⨯r₂) = det C = 0`. So are `p = r₂⨯r₃` and `p = r₃⨯r₁`. When the conic matrix
is a rank 2 matrix (point conic or non-coincident line pair), at least one of these
is a non-zero vector.

Since `C` is symmetric, these cross products are the columns of `adj(C)`.

<a id="conic_direction"></a>

# conic\_direction

<a id="conic_direction.ConicNormFactor"></a>

## ConicNormFactor

```python
class ConicNormFactor(DefinedFunction)
```

([source](../src/lib/conic_direction.py#L26))

Computes a normalization factor (±1) for a conic matrix `C`.

*Geometric meaning*: The equation of the normalized conic `N = ConicNormFactor(C)·C`
is positive at the points [inside](#incidence.is_inside) the conic and negative at
the points [outside](#incidence.is_outside). For real non-degenerate conics, the
inside points are the ones on the focus side(s), through which no real tangent
passes.

*Linear algebra meaning*: The first applicable rule determines the factor.

1. If `det(C) ≠ 0`, the factor `sign(det(C))` makes `det(N)` positive.
2. If the upper left 2×2 block `[[a, b], [b, c]]` is semidefinite and nonzero
   (`b² ≤ a·c` and `a+c ≠ 0`), the factor `-sign(a+c)` makes it negative
   semidefinite in `N`. If `C` is semidefinite, `N` becomes negative semidefinite
   too.
3. If `C` is semidefinite and nonzero, the factor `-sign(f)` where `f = C[2, 2]`
   makes `N` negative semidefinite. After rule 2, this only applies when `f` is the
   only nonzero element of `C`.
4. Otherwise, the factor is 1.

The table lists the definiteness of `N` and of its upper left 2×2 block. Circles
count as ellipses.

| conic               | N             | N[:2, :2]       | factor                   |
|---------------------|---------------|-----------------|--------------------------|
| ellipse             | indefinite    | neg. definite   | `sign(det) = -sign(a+c)` |
| imaginary ellipse   | pos. definite | pos. definite   | `sign(det) = sign(a+c)`  |
| parabola            | indefinite    | neg. semidef. ¹ | `sign(det) = -sign(a+c)` |
| hyperbola           | indefinite    | indefinite      | `sign(det)`              |
| finite point conic  | neg. semidef. | neg. definite   | `-sign(a+c)`             |
| ideal point conic   | neg. semidef. | neg. semidef.   | `-sign(a+c)`             |
| parallel lines      | indefinite    | neg. semidef.   | `-sign(a+c)`             |
| finite double line  | neg. semidef. | neg. semidef.   | `-sign(a+c)`             |
| double ideal line   | neg. semidef. | zero            | `-sign(f)`               |
| crossing lines      | indefinite    | indefinite      | 1                        |
| finite ∪ ideal line | indefinite    | zero            | 1                        |
| zero matrix         | zero          | zero            | 1                        |

¹ Follows from the normalized conic equation being positive at the focus
  ([proof](../src/research/conic_properties/normalized_parabola.py)).

Consequences of the rules above:

1. Makes the inside points of non-degenerate conics evaluate to positive.<br>
   `det(C)·ConicNormFactor(C) = |det(C)|` holds for all conic types.
2. Keeps the normalization continuous: as `ε → 0`, the normalized parabolas
   `y² = εx + k` converge to the normalized parallel lines (`k > 0`), double line
   (`k = 0`) or ideal point conic (`k < 0`).
3. Normalizes the double ideal line the same way as the finite double lines
   (negative semidefinite).
4. Crossing lines, finite ∪ ideal line and the zero matrix have no preferred
   normalization: `ConicNormFactor(C) = ConicNormFactor(-C) = 1`.

`ConicNormFactor` takes an optional `simplifier` callback that simplifies the
polynomials before their signs get determined. Symbolic conics may remain
unevaluated if undecidable. Since the unevaluated function doesn't remember the
simplifier, use `expr.doit(simplifier=...)` to retry the evaluation later.

<a id="conic_direction.ConicNormFactor.__new__"></a>

#### ConicNormFactor.\_\_new\_\_

```python
def __new__(
    cls,
    conic: Conic,
    *,
    simplifier: Simplifier = lambda expr: expr,
    evaluate: bool | None = None,
) -> Expr
```

([source](../src/lib/conic_direction.py#L90))

Creates the factor, simplifying the polynomials with `simplifier`.

<a id="conic_direction.ConicNormFactor.doit"></a>

#### ConicNormFactor.doit

```python
def doit(**hints: object) -> Expr
```

([source](../src/lib/conic_direction.py#L129))

Retries the evaluation, simplifying with the `simplifier` hint.

<a id="conic_direction.hyperbola_sign"></a>

#### hyperbola\_sign

```python
def hyperbola_sign(conic: Conic) -> Expr
```

([source](../src/lib/conic_direction.py#L175))

Returns -1 for conics with `b² > a·c`, 1 otherwise.

| conic                         | value |
|-------------------------------|-------|
| hyperbola, crossing line pair | -1    |
| other conic                   | 1     |

Multiplying a property by it makes the property directed for hyperbolas, while
keeping it positive for parabolas. `sign(a·c - b²)` would do the former, but it is 0
for parabolas.

Directed properties let ellipses and hyperbolas share their identities. E.g.
[focal parameter](#conic.focal_parameter) =
[secondary radius](#central_conic.secondary_radius)² /
[linear eccentricity](#central_conic.linear_eccentricity) holds for both, while an
unsigned focal parameter would need a minus sign for hyperbolas.

<a id="conic_direction.focal_axis_direction"></a>

#### focal\_axis\_direction

```python
def focal_axis_direction(conic: Conic) -> PointVector
```

([source](../src/lib/conic_direction.py#L197))

Returns the ideal point representing the direction of a conic's focal axis.

The focal axis is also known as the transverse axis.

Properties:
- The focal axis is treated as an undirected line; its angle to the horizontal lies
  in the (-π/2, π/2] interval. For the full direction of a parabola, use
  [parabola_direction](#parabola.parabola_direction) instead.
- Returns `[0, 0, 0]ᵀ` for circles and
  [circular conics](#conic_classes.is_circular), including zero-radius circles.
- Point conics constructed by
  [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(ellipse) preserve the
  axis direction of the original real or imaginary ellipse.
- Line pair conics constructed by
  [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(hyperbola) have no
  such property.
- For crossing lines `l₁` and `l₂`, the focal axis of
  [line_pair_conic](#degenerate_conic.line_pair_conic)(l₁, l₂) and
  [angle_bisector](#line.angle_bisector)(l₁, l₂) point in the same direction.
- The focal axis of parallel line pairs and double lines is parallel to the lines.

*Identities*:
- x² : y² : x·y<br>
  &emsp;= ([focal_eigenvalue](#conic_direction.focal_eigenvalue)(conic) - c)
  : ([focal_eigenvalue](#conic_direction.focal_eigenvalue)(conic) - a) :
  b<br>
  &emsp;= (a - [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)(conic))
  : (c - [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)(conic)) :
  b<br>
  where [x, y, 0]ᵀ = focal_axis_direction(conic)
  ([proof](../src/research/conic_properties/axis_direction_eigenvalue_identities.py))

*Formula*:
[research/conic_properties/focus_directrix_eccentricity.py](../src/research/conic_properties/focus_directrix_eccentricity.py)

*Related research* (trigonometric identities):
[research/conic_properties/focal_axis_angle_identities.py](../src/research/conic_properties/focal_axis_angle_identities.py)

<a id="conic_direction.conjugate_axis_direction"></a>

#### conjugate\_axis\_direction

```python
def conjugate_axis_direction(conic: Conic) -> PointVector
```

([source](../src/lib/conic_direction.py#L242))

Returns the ideal point representing the direction of a conic's conjugate axis.

It's equivalent to the ideal point on the directrix.

Properties:
- The conjugate axis is treated as an undirected line; its angle to the horizontal
  lies in the (0, π] interval.
- Returns `[0, 0, 0]ᵀ` for circles and
  [circular conics](#conic_classes.is_circular), including zero-radius circles.
- Point conics constructed by
  [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(ellipse) preserve the
  axis direction of the original real or imaginary ellipse.
- Line pair conics constructed by
  [shrink_conic_to_zero](#central_conic.shrink_conic_to_zero)(hyperbola) have no
  such property.

*Identities*:
- x² : y² : x·y<br>
  &emsp;= ([conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)(conic) - c)
  : ([conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)(conic) - a) :
  b<br>
  &emsp;= (a - [focal_eigenvalue](#conic_direction.focal_eigenvalue)(conic))
  : (c - [focal_eigenvalue](#conic_direction.focal_eigenvalue)(conic)) :
  b<br>
  where [x, y, 0]ᵀ = conjugate_axis_direction(conic)
  ([proof](../src/research/conic_properties/axis_direction_eigenvalue_identities.py))

<a id="conic_direction.focal_eigenvalue"></a>

#### focal\_eigenvalue

```python
def focal_eigenvalue(conic: Conic) -> Expr
```

([source](../src/lib/conic_direction.py#L276))

Computes the focal axis eigenvalue of a conic's upper left 2×2 block.

The [focal axis direction](#conic_direction.focal_axis_direction) is a corresponding
eigenvector. The other eigenvalue is the
[conjugate eigenvalue](#conic_direction.conjugate_eigenvalue).

Return value by conic type:

| conic                              | focal eigenvalue                        |
|------------------------------------|-----------------------------------------|
| ellipse, finite point conic        | the one with the smaller absolute value |
| hyperbola                          | the one with the sign of `det(C)`       |
| imaginary ellipse                  | the one with the larger absolute value  |
| crossing lines                     | the positive one                        |
| circular conics                    | `a = c`                                 |
| parabola                           | 0                                       |
| parallel lines, finite double line | 0                                       |
| ideal point conic                  | 0                                       |
| conics containing the ideal line   | 0                                       |

*Identities*:
- focal_eigenvalue + [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)
  = a + c
- focal_eigenvalue · [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue)
  = a·c - b²
- focal_eigenvalue · [ConicNormFactor](#conic_direction.ConicNormFactor)(conic) ≥
  [conjugate_eigenvalue](#conic_direction.conjugate_eigenvalue) ·
  [ConicNormFactor](#conic_direction.ConicNormFactor)(conic), with equality for
  circular conics and conics containing the ideal line
- focal_eigenvalue = [quadratic_form](#matrix.quadratic_form)(conic,
  [focal_axis_direction](#conic_direction.focal_axis_direction) /
  |[focal_axis_direction](#conic_direction.focal_axis_direction)|)<br>
  Valid for non-circular conics in this form; or for all conics after multiplying
  both sides by |focal_axis_direction|². See
  [Rayleigh quotient](https://en.wikipedia.org/wiki/Rayleigh_quotient).
- focal_eigenvalue ≠ 0 iff the conic is [central](#conic_classes.is_central_conic)

<a id="conic_direction.conjugate_eigenvalue"></a>

#### conjugate\_eigenvalue

```python
def conjugate_eigenvalue(conic: Conic) -> Expr
```

([source](../src/lib/conic_direction.py#L319))

Computes the conjugate axis eigenvalue of a conic's upper left 2×2 block.

The [conjugate axis direction](#conic_direction.conjugate_axis_direction) is a
corresponding eigenvector. The directrices point in this direction too. The other
eigenvalue is the [focal eigenvalue](#conic_direction.focal_eigenvalue).

Return value by conic type:

| conic                              | conjugate eigenvalue                    |
|------------------------------------|-----------------------------------------|
| ellipse, finite point conic        | the one with the larger absolute value  |
| hyperbola                          | the one with the sign of `-det(C)`      |
| imaginary ellipse                  | the one with the smaller absolute value |
| crossing lines                     | the negative one                        |
| circular conics                    | `a = c`                                 |
| parabola                           | `a + c`                                 |
| parallel lines, finite double line | `a + c`                                 |
| ideal point conic                  | `a + c`                                 |
| conics containing the ideal line   | 0                                       |

*Identities*:
- conjugate_eigenvalue + [focal_eigenvalue](#conic_direction.focal_eigenvalue)
  = a + c
- conjugate_eigenvalue · [focal_eigenvalue](#conic_direction.focal_eigenvalue)
  = a·c - b²
- conjugate_eigenvalue · [ConicNormFactor](#conic_direction.ConicNormFactor)(conic)
  ≤ [focal_eigenvalue](#conic_direction.focal_eigenvalue) ·
  [ConicNormFactor](#conic_direction.ConicNormFactor)(conic), with equality for
  circular conics and conics containing the ideal line
- conjugate_eigenvalue = [quadratic_form](#matrix.quadratic_form)(conic,
  [conjugate_axis_direction](#conic_direction.conjugate_axis_direction) /
  |[conjugate_axis_direction](#conic_direction.conjugate_axis_direction)|)<br>
  Valid for non-circular conics in this form; or for all conics after multiplying
  both sides by |conjugate_axis_direction|². See
  [Rayleigh quotient](https://en.wikipedia.org/wiki/Rayleigh_quotient).
- conjugate_eigenvalue ≠ 0, unless the conic contains the ideal line (a = b = c = 0)

<a id="central_conic"></a>

# central\_conic

<a id="central_conic.conic_from_foci_and_radius"></a>

## conic\_from\_foci\_and\_radius

```python
def conic_from_foci_and_radius[F: Real | Complex](
    focus1: FinitePoint, focus2: FinitePoint, primary_radius: F
) -> Conic[F]
```

([source](../src/lib/central_conic.py#L21))

Computes the ellipse or hyperbola with the given focus points and primary radius.

If the radius (center-vertex distance) is negative, takes its absolute value.

*Formula*:
[research/construction/conic_from_foci_and_radius.py](../src/research/construction/conic_from_foci_and_radius.py)

<a id="central_conic.conic_from_center_and_points"></a>

#### conic\_from\_center\_and\_points

```python
def conic_from_center_and_points(
    center: FinitePoint, p1: FinitePoint, p2: FinitePoint, p3: FinitePoint
) -> Conic
```

([source](../src/lib/central_conic.py#L52))

Computes the conic section with the given center and perimeter points.

May return
- an ellipse;
- a hyperbola;
- a parallel line pair;
- zero matrix if the solution is ambiguous, which happens when some of the
  (`center`, `pᵢ`, `pⱼ`) triples are collinear.

*Formula*:
[research/construction/steiner_ellipse.py](../src/research/construction/steiner_ellipse.py)

<a id="central_conic.conic_center"></a>

#### conic\_center

```python
def conic_center(conic: Conic[Complex]) -> Matrix
```

([source](../src/lib/central_conic.py#L96))

Computes the center point of a conic.

Returns the point's coordinates as a 2D column vector, which is real for real
conics.

*Formula*:
[research/conic_properties/conic_center.py](../src/research/conic_properties/conic_center.py)

<a id="central_conic.primary_radius"></a>

#### primary\_radius

```python
def primary_radius(conic: Conic) -> Expr
```

([source](../src/lib/central_conic.py#L115))

Computes the center-vertex distance of a conic.

This corresponds to the semi-major axis length of real ellipses. In case of
[imaginary ellipses](#conic_classes.is_imaginary_ellipse) however the focal axis is
the shorter one in terms of absolute value.

The returned value is:
- a positive number for ellipses and hyperbolas;
- infinity for parabolas;
- an imaginary number for imaginary ellipses;
- `nan` for ideal point conics;
- 0 for the other degenerate conics.

*Identities*:
- primary_radius = √([linear_eccentricity](#central_conic.linear_eccentricity)² +
  [secondary_radius](#central_conic.secondary_radius)²) — for central conics
- primary_radius = [linear_eccentricity](#central_conic.linear_eccentricity) /
  [eccentricity](#conic.eccentricity) — for non-circular conics
- primary_radius = [linear_eccentricity](#central_conic.linear_eccentricity) +
  [focal_length](#conic.focal_length) — for non-degenerate central conics
- primary_radius = 2 · [secondary_radius](#central_conic.secondary_radius)² /
  [latus_rectum](#conic.latus_rectum) — for non-degenerate central conics
- primary_radius =
  √([center_directrix_distance](#central_conic.center_directrix_distance) ·
  [linear_eccentricity](#central_conic.linear_eccentricity)) — for non-circular,
  non-degenerate central conics
- primary_radius =
  [center_directrix_distance](#central_conic.center_directrix_distance) ·
  [eccentricity](#conic.eccentricity) — for non-circular, non-degenerate central
  conics

*Formula*:
[research/conic_properties/conic_radii.py](../src/research/conic_properties/conic_radii.py)

<a id="central_conic.secondary_radius"></a>

#### secondary\_radius

```python
def secondary_radius(conic: Conic) -> Expr
```

([source](../src/lib/central_conic.py#L153))

Computes the semi-conjugate axis length of a conic.

This corresponds to the semi-minor axis length of real ellipses. In case of of
imaginary ellipses however the conjugate axis is the longer one in terms absolute
value. Hyperbolas intersect their conjugate axis at complex points, therefore the
secondary radius will be a complex number.

The returned value is:
- a positive number for ellipses;
- infinity for parabolas;
- an imaginary number for hyperbolas and imaginary ellipses;
- `nan` for ideal point conics;
- 0 for the other degenerate conics.

*Identities*:
- secondary_radius = √([primary_radius](#central_conic.primary_radius)² -
  [linear_eccentricity](#central_conic.linear_eccentricity)²) — for central conics
- secondary_radius = √([focal_parameter](#conic.focal_parameter) ·
  [linear_eccentricity](#central_conic.linear_eccentricity)) — for non-circular,
  non-degenerate central conics
- secondary_radius = √([primary_radius](#central_conic.primary_radius) ·
  [latus_rectum](#conic.latus_rectum) / 2) — for non-degenerate central conics

*Formula*:
[research/conic_properties/conic_radii.py](../src/research/conic_properties/conic_radii.py)

<a id="central_conic.radius_in_direction"></a>

#### radius\_in\_direction

```python
def radius_in_direction(
    conic: Conic, *, direction: Direction | None = None, angle: Real | None = None
) -> Expr
```

([source](../src/lib/central_conic.py#L183))

Computes the length of the conic radius in the given direction.

The radius is the line segment connecting the conic's center and a point on it. Its
direction can be specified either as
- a 2D direction vector: `direction=(dx, dy)`;
- an ideal point on the radius line: `direction=(dx, dy, 0)`;
- an angle to the horizontal in radians: `angle=pi / 2`.

*Formula*:
[research/conic_properties/conic_radius_in_direction.py](../src/research/conic_properties/conic_radius_in_direction.py)

<a id="central_conic.linear_eccentricity"></a>

#### linear\_eccentricity

```python
def linear_eccentricity(conic: Conic) -> Expr
```

([source](../src/lib/central_conic.py#L220))

Computes the linear eccentricity of a conic section.

The linear eccentricity is the distance between the center and a focus point.

Return value by conic type:

| conic                                                       | value           |
|-------------------------------------------------------------|-----------------|
| circle, imaginary circle                                    | 0               |
| other real/imaginary ellipse, hyperbola                     | positive real ¹ |
| parabola                                                    | `zoo`           |
| degenerate [central conic](#conic_classes.is_central_conic) | 0               |
| other degenerate conic                                      | `nan`           |

¹ Real for imaginary ellipses too, as their center and foci are real.

*Identities*:
- linear_eccentricity = √([primary_radius](#central_conic.primary_radius)² -
  [secondary_radius](#central_conic.secondary_radius)²) — for central conics
- linear_eccentricity = [primary_radius](#central_conic.primary_radius) ·
  [eccentricity](#conic.eccentricity)
- linear_eccentricity = [secondary_radius](#central_conic.secondary_radius)² /
  [focal_parameter](#conic.focal_parameter) — for non-degenerate central conics
- linear_eccentricity = [primary_radius](#central_conic.primary_radius) -
  [focal_length](#conic.focal_length) — for non-degenerate central conics
- linear_eccentricity = [primary_radius](#central_conic.primary_radius)² /
  [center_directrix_distance](#central_conic.center_directrix_distance) — for
  non-degenerate central conics
- linear_eccentricity =
  [center_directrix_distance](#central_conic.center_directrix_distance) -
  [focal_parameter](#conic.focal_parameter) — for non-circular, non-degenerate
  central conics

*Related research*:
[research/conic_properties/linear_eccentricity.py](../src/research/conic_properties/linear_eccentricity.py)

<a id="central_conic.center_directrix_distance"></a>

#### center\_directrix\_distance

```python
def center_directrix_distance(conic: Conic) -> Expr
```

([source](../src/lib/central_conic.py#L262))

Computes the signed distance from a conic's center to a directrix.

Return value by conic type:

| conic                                   | distance        |
|-----------------------------------------|-----------------|
| ellipse, hyperbola                      | positive real   |
| circle, imaginary circle                | `zoo` ¹         |
| other imaginary ellipse                 | negative real ² |
| parabola                                | `zoo`           |
| point conic (except zero-radius circle) | 0               |
| crossing line pair                      | 0               |
| other degenerate conic                  | `nan`           |

¹ The directrix is the ideal line.<br>
² The directrix and the corresponding focus lie on opposite sides of the center.

*Sign*: positive when the directrix lies on the same side of the center as the
corresponding focus.

*Identities*:
- center_directrix_distance = [primary_radius](#central_conic.primary_radius)² /
  [linear_eccentricity](#central_conic.linear_eccentricity) — for non-degenerate
  central conics
- center_directrix_distance = [primary_radius](#central_conic.primary_radius) /
  [eccentricity](#conic.eccentricity) — for non-degenerate central conics
- center_directrix_distance =
  [linear_eccentricity](#central_conic.linear_eccentricity) +
  [focal_parameter](#conic.focal_parameter) — for non-degenerate central conics

*Formula*:
[research/conic_properties/center_directrix_distance.py](../src/research/conic_properties/center_directrix_distance.py)

<a id="central_conic.center_to_focus_vector"></a>

#### center\_to\_focus\_vector

```python
def center_to_focus_vector(conic: Conic) -> Matrix
```

([source](../src/lib/central_conic.py#L306))

Returns the 2D vector from a conic's center to one of its foci.

The opposite vector points to the other focus.

Result by conic type:

- Ellipses and hyperbolas: a real vector pointing in the
  [focal axis direction](#conic_direction.focal_axis_direction), like
  [center_to_vertex_vector](#central_conic.center_to_vertex_vector). Circles yield
  `[0, 0]ᵀ`.
- [Imaginary ellipses](#conic_classes.is_imaginary_ellipse): a real vector, since
  their center and foci are real. It points in the focal axis direction, parallel to
  the [primary radius](#central_conic.primary_radius), which for imaginary ellipses
  is the semi-axis with the smaller absolute value. Imaginary circles yield
  `[0, 0]ᵀ`.
- Degenerate [central conics](#conic_classes.is_central_conic), i.e. finite point
  conics and line pairs crossing at a finite point: `[0, 0]ᵀ`.
- Conics without a finite center: the vector has infinite or `nan` elements.

<a id="central_conic.central_conic_foci"></a>

#### central\_conic\_foci

```python
def central_conic_foci(conic: Conic) -> tuple[Matrix, Matrix]
```

([source](../src/lib/central_conic.py#L334))

Computes the focus points of a central conic.

Returns a pair of 2D vectors. For ellipses and hyperbolas, the `i`th focus lies on
the same side of the center as the `i`th vertex returned by
[central_conic_vertices](#central_conic.central_conic_vertices).

<a id="central_conic.central_conic_directrices"></a>

#### central\_conic\_directrices

```python
def central_conic_directrices(conic: Conic) -> tuple[Line, Line]
```

([source](../src/lib/central_conic.py#L346))

Computes the directrices of a central conic.

The `i`th directrix belongs to the `i`th focus returned by
[central_conic_foci](#central_conic.central_conic_foci). For non-degenerate conics,
it's the focus's [polar line](#conic.polar_line) up to scale.

This function is only meaningful for central conics. For parabolas, use
[parabola_directrix](#parabola.parabola_directrix) instead, or
[directrices](#conic.directrices) for any conic.

Result by conic type:

| conic                                                | result             |
|------------------------------------------------------|--------------------|
| hyperbola, ellipse (not circle)                      | directrices        |
| imaginary ellipse (not circle)                       | directrices (real) |
| circle, imaginary circle                             | 2x ideal line      |
| zero-radius circle                                   | 2x `[0, 0, 0]ᵀ`    |
| other finite point conic, crossing lines             | 2x conjugate axis  |
| [non-central conic](#conic_classes.is_central_conic) | 2x `[0, 0, 0]ᵀ`    |

*Sign*: each directrix's [normal vector](#line.line_normal) points in the direction
from its focus to the center. Hence an ellipse lies on the
[positive side](#distance.point_line_distance) of both directrices, and each
hyperbola branch on the negative side of its own directrix. The orientation of
coinciding directrices is unspecified.

*Identities* for all central conics:
- [point_line_distance](#distance.point_line_distance)(center, directrixᵢ) =
  [center_directrix_distance](#central_conic.center_directrix_distance)(conic)
- [point_line_distance](#distance.point_line_distance)(focusᵢ, directrixᵢ) =
  [focal_parameter](#conic.focal_parameter)(conic)

*Formula*:
[research/conic_properties/focus_directrix_eccentricity.py](../src/research/conic_properties/focus_directrix_eccentricity.py)

<a id="central_conic.center_to_vertex_vector"></a>

#### center\_to\_vertex\_vector

```python
def center_to_vertex_vector(conic: Conic) -> Matrix
```

([source](../src/lib/central_conic.py#L404))

Vector from the center of a conic to one of its vertices.

The negated vector points to the opposite vertex.

Returns a 2D column vector.

Result by conic type:

| conic                                | vector                                |
|--------------------------------------|---------------------------------------|
| non-circular ellipse                 | real; angle to x-axis ∈ `(−π/2, π/2]` |
| non-circular imaginary ellipse       | purely imaginary                      |
| real or imaginary circle             | `[nan, nan]ᵀ`                         |
| hyperbola                            | real; angle to x-axis ∈ `(−π/2, π/2]` |
| parabola                             | infinite or `nan` components          |
| zero-radius circle                   | `[nan, nan]ᵀ`                         |
| other finite point conic             | `[0, 0]ᵀ`                             |
| line pair crossing at a finite point | `[0, 0]ᵀ`                             |
| other degenerate conic               | `[nan, nan]ᵀ`                         |

<a id="central_conic.central_conic_vertices"></a>

#### central\_conic\_vertices

```python
def central_conic_vertices(conic: Conic) -> tuple[Matrix, Matrix]
```

([source](../src/lib/central_conic.py#L429))

Computes the vertices of a central conic.

Returns a pair of 2D column vectors.

Result by conic type:

| conic                                | vertices                           |
|--------------------------------------|------------------------------------|
| non-circular ellipse                 | real                               |
| non-circular imaginary ellipse       | complex: center ± imaginary vector |
| real or imaginary circle             | `[nan, nan]ᵀ`, twice               |
| hyperbola                            | real                               |
| parabola                             | `[nan, nan]ᵀ`, twice               |
| zero-radius circle                   | `[nan, nan]ᵀ`, twice               |
| other finite point conic             | the center, twice                  |
| line pair crossing at a finite point | the center, twice                  |
| other degenerate conic               | `[nan, nan]ᵀ`, twice               |

<a id="central_conic.center_to_covertex_vector"></a>

#### center\_to\_covertex\_vector

```python
def center_to_covertex_vector(conic: Conic) -> Matrix
```

([source](../src/lib/central_conic.py#L453))

Vector from the center of a conic to one of its covertices.

The negated vector points to the opposite covertex.

Returns a 2D column vector.

Result by conic type:

| conic                                | vector                           |
|--------------------------------------|----------------------------------|
| non-circular ellipse                 | real; angle to x-axis ∈ `(0, π]` |
| non-circular imaginary ellipse       | purely imaginary                 |
| real or imaginary circle             | `[nan, nan]ᵀ`                    |
| hyperbola                            | purely imaginary                 |
| parabola                             | infinite or `nan` components     |
| zero-radius circle                   | `[nan, nan]ᵀ`                    |
| other finite point conic             | `[0, 0]ᵀ`                        |
| line pair crossing at a finite point | `[0, 0]ᵀ`                        |
| other degenerate conic               | `[nan, nan]ᵀ`                    |

<a id="central_conic.central_conic_covertices"></a>

#### central\_conic\_covertices

```python
def central_conic_covertices(conic: Conic) -> tuple[Matrix, Matrix]
```

([source](../src/lib/central_conic.py#L478))

Computes the covertices of a central conic.

The covertices are the endpoints of the minor axis of an ellipse. For hyperbolas,
they are complex points.

Returns a pair of 2D column vectors.

Result by conic type:

| conic                                | covertices                         |
|--------------------------------------|------------------------------------|
| non-circular ellipse                 | real                               |
| non-circular imaginary ellipse       | complex: center ± imaginary vector |
| real or imaginary circle             | `[nan, nan]ᵀ`, twice               |
| hyperbola                            | complex: center ± imaginary vector |
| parabola                             | `[nan, nan]ᵀ`, twice               |
| zero-radius circle                   | `[nan, nan]ᵀ`, twice               |
| other finite point conic             | the center, twice                  |
| line pair crossing at a finite point | the center, twice                  |
| other degenerate conic               | `[nan, nan]ᵀ`, twice               |

<a id="central_conic.shrink_conic_to_zero"></a>

#### shrink\_conic\_to\_zero

```python
def shrink_conic_to_zero(conic: Conic) -> Conic
```

([source](../src/lib/central_conic.py#L505))

Scales a conic section from its center with a factor of zero.

Turns hyperbolas to line pair conics consisting of their asymptotes, and ellipses to
point conics.

This transformation is only meaningful for
[central conics](#conic_classes.is_central_conic): for other conic types the result
matrix will have infinite or `nan` elements.

*Formula*:
[research/transformation/scale_conic_from_center.py](../src/research/transformation/scale_conic_from_center.py)

<a id="circle"></a>

# circle

<a id="circle.circle"></a>

## circle

```python
def circle[F: Real | Complex](
    center: FinitePoint, *, r: F | None = None, point: Point | None = None
) -> Conic[F]
```

([source](../src/lib/circle.py#L12))

Creates a circle from its center and either its radius or a point on it.

Exactly one of `r` and `point` must be specified.

The conic's value at the center is non-negative (`r²` for a finite radius `r`), so
the sign of the matrix is the same for both constructions.

If `center` is an ideal point, the result is a matrix with `nan` and/or `zoo`
entries. If `point` is an ideal point and the center is finite, the result is the
double ideal line.

*Formula*:
[research/construction/circle.py](../src/research/construction/circle.py)

<a id="circle.circle_radius"></a>

#### circle\_radius

```python
def circle_radius(conic: Conic) -> Expr
```

([source](../src/lib/circle.py#L48))

Computes the radius of a circular or a finite point conic.

Return value by conic type:

- *Real circles*: the positive radius.
- *Imaginary circles*: an imaginary number.
- *Finite point conics*: 0, including non-circular ones.
- *Other conics*: not meaningful.

*Formula*:
[research/conic_properties/circle_radius.py](../src/research/conic_properties/circle_radius.py)

<a id="circle.director_circle"></a>

#### director\_circle

```python
def director_circle(conic: Conic) -> Conic
```

([source](../src/lib/circle.py#L65))

Computes the director circle of a conic.

It's also called orthoptic circle or Fermat–Apollonius circle. It's the locus of
points from which the two tangents of the conic are perpendicular.

Return value by conic type:

- *Ellipses*: a real circle.
- *Hyperbolas*: a real circle, zero-radius circle or imaginary circle for acute,
  rectangular and obtuse hyperbolas, respectively.
- *Imaginary ellipses*: an imaginary circle.
- *Parabolas*: the line pair of the [directrix](#parabola.parabola_directrix) and
  the ideal line.
- *Finite point conics and line pairs crossing at a finite point*: a zero-radius
  circle at that point.
- *Ideal point conics and line pairs crossing at an ideal point*: the double ideal
  line.
- *Double lines and the zero matrix*: the zero matrix.

*Definition*: <https://en.wikipedia.org/wiki/Director_circle><br>
*Formula*:
[research/construction/director_circle.py](../src/research/construction/director_circle.py)

<a id="circle.UNIT_CIRCLE"></a>

#### UNIT\_CIRCLE

The circle at the origin with radius 1.

<a id="circle.IMAGINARY_UNIT_CIRCLE"></a>

#### IMAGINARY\_UNIT\_CIRCLE

The circle at the origin with radius 𝑖.

<a id="ellipse"></a>

# ellipse

<a id="ellipse.ellipse"></a>

## ellipse

```python
def ellipse[F: Real | Complex](
    center: FinitePoint,
    r1: F,
    r2: F,
    *,
    r1_angle: Real | None = None,
    r1_direction: Direction | None = None,
) -> Conic[F]
```

([source](../src/lib/ellipse.py#L14))

Constructs an ellipse from its center, radii, and either the direction vector of
the first radius or its angle to horizontal.

If neither `r1_angle` nor `r1_direction` is given, `r1` is horizontal. The signs of
the radii don't matter.

Result by the radii:

| `r1`      | `r2`      | result                                    |
|-----------|-----------|-------------------------------------------|
| real, ≠ 0 | real, ≠ 0 | ellipse; circle if `r1² = r2²`            |
| real, ≠ 0 | imaginary | hyperbola with focal axis along `r1`      |
| imaginary | real, ≠ 0 | hyperbola with focal axis along `r2`      |
| imaginary | imaginary | imaginary ellipse                         |
| ≠ 0       | 0         | double line through the center along `r1` |
| 0         | ≠ 0       | double line through the center along `r2` |
| 0         | 0         | zero matrix                               |

`r1_direction` doesn't have to be a unit vector. If it's the zero vector, the result
is the zero matrix.

*Formula*:
[research/construction/ellipse_from_params.py](../src/research/construction/ellipse_from_params.py)

<a id="ellipse.ellipse_from_foci_and_point"></a>

#### ellipse\_from\_foci\_and\_point

```python
def ellipse_from_foci_and_point(
    focus1: FinitePoint, focus2: FinitePoint, point: FinitePoint
) -> Conic
```

([source](../src/lib/ellipse.py#L70))

Constructs an ellipse from its focus points and an incident point.

Result by the points' positions:

| foci       | point                       | result                       |
|------------|-----------------------------|------------------------------|
| coincident | at the foci                 | zero matrix                  |
| coincident | elsewhere                   | circle                       |
| distinct   | between the foci, inclusive | double line through the foci |
| distinct   | elsewhere                   | ellipse                      |

The points must be finite. If any of them is ideal, the result contains `nan`
elements.

*Formula*:
[research/construction/ellipse_from_foci_and_point.py](../src/research/construction/ellipse_from_foci_and_point.py)

<a id="hyperbola"></a>

# hyperbola

<a id="hyperbola.UNIT_HYPERBOLA"></a>

#### UNIT\_HYPERBOLA

The x² - y² = 1 hyperbola.
https://en.wikipedia.org/wiki/Unit_hyperbola

<a id="hyperbola.hyperbola_from_foci_and_point"></a>

#### hyperbola\_from\_foci\_and\_point

```python
def hyperbola_from_foci_and_point(
    focus1: FinitePoint, focus2: FinitePoint, point: FinitePoint
) -> Conic
```

([source](../src/lib/hyperbola.py#L18))

Constructs a hyperbola from its focus points and an incident point.

*Formula*:
[research/construction/conic_from_foci_and_radius.py](../src/research/construction/conic_from_foci_and_radius.py)

<a id="hyperbola.asymptote_focal_axis_angle"></a>

#### asymptote\_focal\_axis\_angle

```python
def asymptote_focal_axis_angle(hyperbola: Conic) -> Expr
```

([source](../src/lib/hyperbola.py#L32))

Computes the angle between the axis and an asymptote of a hyperbola.

Return values for other conics:
- *non-degenarate conics*
  - parabolas: 0
  - real and imaginary circles: infinity
  - other real ellipses: imaginary angle (`acos(x)`; `x > 1`)
  - non-circular complex ellipses: complex angle
- *point conics*
  - zero-radius circles: infinity
  - non-circular finite point conics: imaginary angle
  - ideal point conics: 0
- *line pairs*
  - crossing lines: positive angle; α or π/2-α depending on the lines' directions
  - parallel lines, double lines: 0
  - conics containing the ideal line: `nan`

*Identities*:
- asymptote_focal_axis_angle = acos(1 / [eccentricity](#conic.eccentricity))

*Research*:
[research/conic_properties/asymptote_angle.py](../src/research/conic_properties/asymptote_angle.py)

<a id="hyperbola.asymptote_conic"></a>

#### asymptote\_conic

```python
def asymptote_conic(hyperbola: Conic) -> Conic
```

([source](../src/lib/hyperbola.py#L62))

Computes the line pair conic representing the hyperbola's asymptotes.

Turns ellipses into point conics at their center, preserving the axis directions.
The function is equivalent to
[shrink_conic_to_zero](#central_conic.shrink_conic_to_zero).

For non-degenerate hyperbolas, the asymptotes are the tangents through the center:
[tangent_pair_conic](#conic.tangent_pair_conic)`(hyperbola, center)`.

*Research*:
[research/construction/asymptote_conic.py](../src/research/construction/asymptote_conic.py)

<a id="parabola"></a>

# parabola

<a id="parabola.parabolas_through_points"></a>

#### parabolas\_through\_points

```python
def parabolas_through_points(
    p1: Point[Complex], p2: Point[Complex], p3: Point[Complex], p4: Point[Complex]
) -> tuple[Conic[Complex], Conic[Complex]]
```

([source](../src/lib/parabola.py#L13))

Computes the two parabolas that go through four points.

Same as [conics_from_points_and_tangent](#conic.conics_from_points_and_tangent) with
the ideal line as the tangent, but simpler to evaluate.

Result for real, distinct points. The quadrilaterals are the ones the points are
vertices of, in any order. The sign is that of
`z₁z₂z₃z₄·[p₁ p₂ p₃][p₁ p₂ p₄][p₁ p₃ p₄][p₂ p₃ p₄]`, where `zᵢ` is the last
coordinate of `pᵢ` and `[pᵢ pⱼ pₖ]` is the determinant of three points.

| sign | points                                  | result                          |
|------|-----------------------------------------|---------------------------------|
| +    | convex quadrilateral, no parallel sides | real parabolas                  |
| +    | trapezoid, not a parallelogram          | a parabola + the parallel sides |
| +    | parallelogram                           | the pairs of parallel sides     |
| -    | concave quadrilateral                   | complex conjugate parabolas ¹   |
| 0    | three collinear, no ideal point         | 2x same line pair ²             |
| 0    | three collinear, one of them ideal      | 2x same line pair ² ⁴           |
| 0    | three collinear, the fourth ideal       | 2x same line pair ³             |
| 0    | one ideal, no three collinear           | 2x same parabola                |
| 0    | two ideal, any collinearity             | 2x same line pair ³ ⁴           |
| 0    | three ideal                             | zero matrices                   |
| 0    | four collinear                          | zero matrices                   |

¹ See [is_complex_parabola](#conic_classes.is_complex_parabola).<br>
² The line through the three collinear points and its parallel through the fourth
point.<br>
³ The line through the finite points and the ideal line.<br>
⁴ Depending on the order of the points, one of them may be a zero matrix.

Two coincident points result in zero matrices.

<a id="parabola.parabola_directrix"></a>

#### parabola\_directrix

```python
def parabola_directrix(parabola: Conic) -> Line
```

([source](../src/lib/parabola.py#L85))

Computes the directrix of a parabola.

For ellipses and hyperbolas, use
[central_conic_directrices](#central_conic.central_conic_directrices) instead.

Result by conic type:

| conic                                            | result                       |
|--------------------------------------------------|------------------------------|
| parabola                                         | directrix                    |
| [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
| non-coincident parallel lines                    | ideal line                   |
| finite ∪ ideal line                              | ideal line                   |
| ideal point conic                                | ideal line                   |
| coincident lines                                 | `[0, 0, 0]ᵀ`                 |
| zero matrix                                      | `[0, 0, 0]ᵀ`                 |

¹ Central conics have two directrices. The formula would yield neither, only a line
  with no geometric meaning. To avoid returning it, the function raises an error
  whenever SymPy can prove that the conic is central.

*Sign*: the [normal vector](#line.line_normal) points toward the focus, so the
parabola lies on the [positive side](#distance.point_line_distance) of the
directrix.

*Formula*:
[research/conic_properties/focus_directrix_eccentricity.py](../src/research/conic_properties/focus_directrix_eccentricity.py)

<a id="parabola.parabola_focus"></a>

#### parabola\_focus

```python
def parabola_focus(parabola: Conic) -> PointVector
```

([source](../src/lib/parabola.py#L127))

Computes the focus of a parabola.

For ellipses and hyperbolas, use
[central_conic_foci](#central_conic.central_conic_foci) instead.

Result by conic type:

| conic                                            | result                       |
|--------------------------------------------------|------------------------------|
| parabola                                         | focus                        |
| [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
| degenerate non-central conic                     | `[0, 0, 0]ᵀ`                 |

¹ Central conics have two foci. The formula would yield neither, only a point with
  no geometric meaning. To avoid returning it, the function raises an error whenever
  SymPy can prove that the conic is central.

*Formula*:
[research/conic_properties/focus_directrix_eccentricity.py](../src/research/conic_properties/focus_directrix_eccentricity.py)

<a id="parabola.parabola_vertex"></a>

#### parabola\_vertex

```python
def parabola_vertex(parabola: Conic) -> Matrix
```

([source](../src/lib/parabola.py#L151))

Computes the parabola's vertex.

Returns the point's coordinates as a 2D column vector.

*Formula*:
[research/conic_properties/parabola_vertex.py](../src/research/conic_properties/parabola_vertex.py)

<a id="parabola.parabola_direction"></a>

#### parabola\_direction

```python
def parabola_direction(parabola: Conic) -> PointVector
```

([source](../src/lib/parabola.py#L166))

Computes the direction of a parabola modulo 2π.

Unlike [focal_axis_direction](#conic_direction.focal_axis_direction), which
determines the direction only modulo π, this function resolves the full orientation.

Returns the ideal point representing the parabola’s direction. This point coincides
with both the ideal point lying on the parabola and its
[projective_conic_center](#conic.projective_conic_center).

<a id="parabola.parabola_axis"></a>

#### parabola\_axis

```python
def parabola_axis(parabola: Conic) -> Line
```

([source](../src/lib/parabola.py#L182))

Computes a parabola's focal axis line.

It's the polar line corresponding to the ideal point on the directrix.

For ellipses and hyperbolas, use [focal_axis](#conic.focal_axis) instead.

Result by conic type:

| conic                                            | result                       |
|--------------------------------------------------|------------------------------|
| parabola                                         | focal axis                   |
| [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
| degenerate non-central conic                     | `[0, 0, 0]ᵀ`                 |

¹ The formula would yield a line with no geometric meaning instead of the focal
  axis. To avoid returning it, the function raises an error whenever SymPy can prove
  that the conic is central.

<a id="parabola.parabola_focal_parameter"></a>

#### parabola\_focal\_parameter

```python
def parabola_focal_parameter(parabola: Conic) -> Expr
```

([source](../src/lib/parabola.py#L207))

Computes the parabola's focus-directrix distance.

Simplified, branch-free version of [focal_parameter](#conic.focal_parameter) for
parabolas. Use the general function for ellipses and hyperbolas.

Result by conic type:

| conic                                            | result                       |
|--------------------------------------------------|------------------------------|
| parabola                                         | focal parameter              |
| [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
| parallel or coincident finite lines              | 0                            |
| ideal point conic                                | 0                            |
| conic containing the ideal line                  | `nan`                        |

¹ The formula would yield a value with no geometric meaning. To avoid returning it,
  the function raises an error whenever SymPy can prove that the conic is central.

*Identities*:
- parabola_focal_parameter = 2 ·
  [parabola_focal_length](#parabola.parabola_focal_length)
- parabola_focal_parameter =
  [parabola_latus_rectum](#parabola.parabola_latus_rectum) / 2

*Formula*:
[research/conic_properties/focal_parameter.py](../src/research/conic_properties/focal_parameter.py)

<a id="parabola.parabola_focal_param_vector"></a>

#### parabola\_focal\_param\_vector

```python
def parabola_focal_param_vector(parabola: Conic) -> Matrix
```

([source](../src/lib/parabola.py#L241))

Computes the vector from the parabola's focus to its directrix, perpendicular to
the directrix.

Returns a 2D column vector.

Result by conic type:

| conic                                            | result                       |
|--------------------------------------------------|------------------------------|
| parabola                                         | focus → directrix vector     |
| [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
| parallel or coincident finite lines              | `[0, 0]ᵀ`                    |
| ideal point conic                                | `[0, 0]ᵀ`                    |
| conic containing the ideal line                  | `[nan, nan]ᵀ`                |

¹ The formula would yield a vector with no geometric meaning. To avoid returning it,
  the function raises an error whenever SymPy can prove that the conic is central.

*Formula*:
[research/conic_properties/parabola_focal_param_vector.py](../src/research/conic_properties/parabola_focal_param_vector.py)

<a id="parabola.parabola_focal_length"></a>

#### parabola\_focal\_length

```python
def parabola_focal_length(parabola: Conic) -> Expr
```

([source](../src/lib/parabola.py#L269))

Computes the parabola's focal length, i.e. the distance between its focus and
vertex. Also known as the periapsis distance.

Simplified, branch-free version of [focal_length](#conic.focal_length) for
parabolas. Use the general function for ellipses and hyperbolas.

Result by conic type:

| conic                                            | result                       |
|--------------------------------------------------|------------------------------|
| parabola                                         | focal length                 |
| [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
| parallel or coincident finite lines              | 0                            |
| ideal point conic                                | 0                            |
| conic containing the ideal line                  | `nan`                        |

¹ The formula would yield a value with no geometric meaning. To avoid returning it,
  the function raises an error whenever SymPy can prove that the conic is central.

*Identities*:
- parabola_focal_length =
  [parabola_focal_parameter](#parabola.parabola_focal_parameter) / 2<br>
  (proof: focal length / (focal parameter - focal length) = eccentricity = 1)
- parabola_focal_length =
  [parabola_latus_rectum](#parabola.parabola_latus_rectum) / 4

<a id="parabola.parabola_latus_rectum"></a>

#### parabola\_latus\_rectum

```python
def parabola_latus_rectum(parabola: Conic) -> Expr
```

([source](../src/lib/parabola.py#L299))

Computes the length of the parabola's chord through the focus, parallel to the
directrix.

Simplified, branch-free version of [latus_rectum](#conic.latus_rectum) for
parabolas. Use the general function for ellipses and hyperbolas.

Result by conic type:

| conic                                            | result                       |
|--------------------------------------------------|------------------------------|
| parabola                                         | latus rectum                 |
| [central conic](#conic_classes.is_central_conic) | `ValueError` (best effort) ¹ |
| parallel or coincident finite lines              | 0                            |
| ideal point conic                                | 0                            |
| conic containing the ideal line                  | `nan`                        |

¹ The formula would yield a value with no geometric meaning. To avoid returning it,
  the function raises an error whenever SymPy can prove that the conic is central.

*Identities*:
- parabola_latus_rectum = 2 ·
  [parabola_focal_parameter](#parabola.parabola_focal_parameter)<br>
  (proof: semi-latus rectum / focal parameter = eccentricity = 1)
- parabola_latus_rectum = 4 ·
  [parabola_focal_length](#parabola.parabola_focal_length)

*Formula*:
[research/conic_properties/latus_rectum.py](../src/research/conic_properties/latus_rectum.py)

<a id="polar_conic"></a>

# polar\_conic

Utilities for conic sections in polar parametric form.

Polar conic sections are represented as parametric curves with angle θ, where each point
is the image of a point on the unit circle (`x² + y² = 1`) under a projective
transformation:

```
       ⎡a  b  c⎤   ⎡cos θ⎤
C(θ) = ⎢d  e  f⎥ * ⎢sin θ⎥
       ⎣g  h  i⎦   ⎣  1  ⎦
```

<a id="polar_conic.POLAR_UNIT_CIRCLE"></a>

#### POLAR\_UNIT\_CIRCLE

The circle at the origin with radius 1, in polar matrix form.

<a id="polar_conic.PolarStart"></a>

## PolarStart

```python
class PolarStart(Enum)
```

([source](../src/lib/polar_conic.py#L44))

Specifies which point of a conic in polar form corresponds to angle 0.

<a id="polar_conic.PolarStart.VERTEX"></a>

#### VERTEX

A vertex of the conic.

<a id="polar_conic.PolarStart.COVERTEX"></a>

#### COVERTEX

A co-vertex of the conic.

<a id="polar_conic.PolarStart.IDEAL_POINT"></a>

#### IDEAL\_POINT

An ideal point of the conic.

<a id="polar_conic.PolarStart.HORIZONTAL"></a>

#### HORIZONTAL

An endpoint of the horizontal diameter.

<a id="polar_conic.PolarStart.VERTICAL"></a>

#### VERTICAL

An endpoint of the vertical diameter.

<a id="polar_conic.point_at_angle"></a>

#### point\_at\_angle

```python
def point_at_angle(polar_conic: PolarConic, theta: Real) -> PointVector
```

([source](../src/lib/polar_conic.py#L63))

Computes the coordinates of the projective point on a polar conic corresponding
to a certain angle.

<a id="polar_conic.angle_at_point"></a>

#### angle\_at\_point

```python
def angle_at_point(polar_conic: PolarConic, point: Point) -> Expr
```

([source](../src/lib/polar_conic.py#L70))

Computes the polar angle corresponding to a point on a polar conic.

The result is unspecified if the point is not on the conic.

<a id="polar_conic.tangent_at_angle"></a>

#### tangent\_at\_angle

```python
def tangent_at_angle(polar_conic: PolarConic, angle_radians: Real) -> Line
```

([source](../src/lib/polar_conic.py#L81))

Computes the tangent line to a polar conic at the given angle.

*Formula*:
[research/conic_properties/polar_conic_tangents.py](../src/research/conic_properties/polar_conic_tangents.py)

<a id="polar_conic.curvature_sign_at_angle"></a>

#### curvature\_sign\_at\_angle

```python
def curvature_sign_at_angle(polar_conic: PolarConic, angle_radians: Real) -> Expr
```

([source](../src/lib/polar_conic.py#L91))

Tells which direction a polar conic turns at an angle.

- *Positive*: the curve turns left (counterclockwise).
- *Negative*: the curve turns right (clockwise).
- *Zero*: the curve point at the angle is an ideal point.

*Formula*:
[research/conic_properties/polar_conic_curvature_sign.py](../src/research/conic_properties/polar_conic_curvature_sign.py)

<a id="polar_conic.polar_conic_center"></a>

#### polar\_conic\_center

```python
def polar_conic_center(polar_conic: PolarConic) -> PointVector
```

([source](../src/lib/polar_conic.py#L106))

Computes the projective center of a conic in polar form.

Equivalent to [projective_conic_center](#conic.projective_conic_center) for
non-degenerate conics: returns a finite point for ellipses and hyperbolas, the
ideal point for parabolas.

*Formula*:
[research/conic_properties/polar_conic_center.py](../src/research/conic_properties/polar_conic_center.py)

<a id="polar_conic.antipodal_center"></a>

#### antipodal\_center

```python
def antipodal_center(polar_conic: PolarConic) -> PointVector
```

([source](../src/lib/polar_conic.py#L120))

Computes the common point of a polar conic's secants between angles α and α+π.

It's the image of the unit circle's center under the polar matrix, also known as the
[Frégier point](http://users.math.uoc.gr/~pamfilos/eGallery/problems/InvolutiveHomography.html)
of the involution α ↦ α+π on the conic.

<a id="polar_conic.conic_from_polar_matrix"></a>

#### conic\_from\_polar\_matrix

```python
def conic_from_polar_matrix(polar_conic: PolarConic) -> Conic
```

([source](../src/lib/polar_conic.py#L130))

Transforms a conic from polar to quadratic form.

The algorithm is essentially applying the polar matrix as a projective
transformation on the unit circle.

<a id="polar_conic.ellipse_to_polar_matrix"></a>

#### ellipse\_to\_polar\_matrix

```python
def ellipse_to_polar_matrix(
    ellipse: Conic, start: PolarStart = PolarStart.HORIZONTAL
) -> PolarConic
```

([source](../src/lib/polar_conic.py#L140))

Converts an ellipse to a polar conic matrix representation.

The resulting polar form has the following properties:
- The vertices and covertices are separated by an angular distance of π/2.
- The homogeneous z-coordinates of all points on the curve are equal to 1.
- The curve goes counterclockwise. To reverse its direction, negate the middle
  column of the matrix.
- The point corresponding to angle 0 is determined by the `start` parameter, which
  can be `HORIZONTAL`, `VERTICAL`, `VERTEX` or `COVERTEX`.

Circles have no vertices: use `HORIZONTAL` or `VERTICAL` for them.

*Identities*:
- [antipodal_center](#polar_conic.antipodal_center)(ellipse_to_polar_matrix(e)) =
  [conic_center](#central_conic.conic_center)(e)

*Formula*:
[research/construction/polar_ellipse.py](../src/research/construction/polar_ellipse.py)

<a id="polar_conic.hyperbola_to_polar_matrix"></a>

#### hyperbola\_to\_polar\_matrix

```python
def hyperbola_to_polar_matrix(
    hyperbola: Conic, start: PolarStart = PolarStart.VERTEX
) -> PolarConic
```

([source](../src/lib/polar_conic.py#L217))

Converts a hyperbola to a polar conic matrix representation.

The resulting polar form has the following properties:
- The vertices and ideal points are separated by an angular distance of π/2.
- The point corresponding to angle 0 is determined by the `start` parameter, which
  can be `VERTEX` or `IDEAL_POINT`.

*Identities*:
- [antipodal_center](#polar_conic.antipodal_center)(hyperbola_to_polar_matrix(h)) =
  [focal_axis_direction](#conic_direction.focal_axis_direction)(h) — up to scale

*Formula*:
[research/construction/polar_hyperbola.py](../src/research/construction/polar_hyperbola.py)

<a id="polar_conic.parabola_to_polar_matrix"></a>

#### parabola\_to\_polar\_matrix

```python
def parabola_to_polar_matrix(
    parabola: Conic, start: PolarStart = PolarStart.VERTEX
) -> PolarConic
```

([source](../src/lib/polar_conic.py#L263))

Converts a parabola to a polar conic matrix representation.

The resulting polar form has the following properties:
- The vertex and the ideal point are separated by an angular distance of π. The
  endpoints of the latus rectum are halfway between them.
- Angles are measured at the focus, counterclockwise from the direction of the
  starting point.
- The curve goes counterclockwise.
- The point corresponding to angle 0 is determined by the `start` parameter, which
  can be `VERTEX` or `IDEAL_POINT`.

*Identities*:
- [antipodal_center](#polar_conic.antipodal_center)(parabola_to_polar_matrix(p)) =
  [parabola_focus](#parabola.parabola_focus)(p) — up to scale

*Formula*:
[research/construction/polar_parabola.py](../src/research/construction/polar_parabola.py)

<a id="polar_conic.rotate_polar_param"></a>

#### rotate\_polar\_param

```python
def rotate_polar_param(polar_conic: PolarConic, start_angle: Real) -> PolarConic
```

([source](../src/lib/polar_conic.py#L310))

Shifts the angle origin of a polar conic's parametrization.

* `P'(θ) = P(θ + start_angle)` for all `θ`
* `P'` traces the same conic as `P`

*Formula*:
[research/transformation/rotate_points_along_polar_conic.py](../src/research/transformation/rotate_points_along_polar_conic.py)

<a id="distance"></a>

# distance

<a id="distance.point_point_distance"></a>

#### point\_point\_distance

```python
def point_point_distance(point1: Point, point2: Point) -> Expr
```

([source](../src/lib/distance.py#L12))

Computes the distance between two points.

The result doesn't depend on the points' homogeneous scaling. For complex points
it's the principal square root of the squared distance.

Special cases:
- the distance between finite and ideal points is infinity
- the distance between two ideal points is `nan`

<a id="distance.point_line_distance"></a>

#### point\_line\_distance

```python
def point_line_distance(point: FinitePoint, line: Line | MatrixExpr) -> Expr
```

([source](../src/lib/distance.py#L32))

Computes the signed distance between a point and a projective line.

*Sign*: positive on the side the line's [normal vector](#line.line_normal) points
to, negative on the other side. Negating the line flips the sign.

Special cases:
- the distance between finite points and the ideal line is `zoo` (unsigned infinity)
- the distance between ideal points and any line is `nan`

<a id="distance.parallel_line_distance"></a>

#### parallel\_line\_distance

```python
def parallel_line_distance(line1: Line, line2: Line) -> Expr
```

([source](../src/lib/distance.py#L49))

Computes the signed distance between two parallel lines.

The return value is positive if the two lines have the same direction, negative
otherwise.

Special cases:
- Returns infinity if one of the lines is the ideal line.
- Returns `nan` if both lines are ideal lines.
- Raises a `ValueError` if the lines are provably not parallel.
- Returns an unspecified value if the lines cross at a finite point, but Sympy
  cannot prove this fact.

<a id="incidence"></a>

# incidence

<a id="incidence.line_contains_point"></a>

#### line\_contains\_point

```python
def line_contains_point(
    line: Line[Complex] | MatrixExpr,
    point: Point[Complex] | MatrixExpr,
    *,
    simplifier: Simplifier = expand,
) -> bool | None
```

([source](../src/lib/incidence.py#L24))

Tells whether `point` is on `line`.

Takes an optional `simplifier` callback that simplifies the incidence polynomial
before it gets compared to zero. Returns `None` if the result is undecidable.

<a id="incidence.conic_contains_point"></a>

#### conic\_contains\_point

```python
def conic_contains_point(
    conic: Conic[Complex] | MatrixExpr,
    point: Point[Complex] | MatrixExpr,
    *,
    simplifier: Simplifier = expand,
) -> bool | None
```

([source](../src/lib/incidence.py#L40))

Checks if a point lies on a conic.

Takes an optional `simplifier` callback that simplifies the incidence polynomial
before it gets compared to zero. Returns `None` if the result is undecidable.

<a id="incidence.conic_contains_line"></a>

#### conic\_contains\_line

```python
def conic_contains_line(
    conic: Conic[Complex], line: Line[Complex], *, simplifier: Simplifier = expand
) -> bool | None
```

([source](../src/lib/incidence.py#L54))

Checks if a line lies on a conic.

Takes an optional `simplifier` callback that simplifies the elements of the
containment matrix before it gets compared to zero. Returns `None` if the result is
undecidable.

*Formula*:
[research/incidence/conic_line_containment.py](../src/research/incidence/conic_line_containment.py)

<a id="incidence.is_tangent"></a>

#### is\_tangent

```python
def is_tangent(
    conic: Conic[Complex],
    line: Line[Complex] | MatrixExpr,
    *,
    simplifier: Simplifier = expand,
) -> bool | None
```

([source](../src/lib/incidence.py#L73))

Tells whether a line is tangent to a conic, i.e. it intersects the conic at two
coinciding points.

Special cases:
- Line pair conics: lines through the intersection of the pair are tangent,
  including the lines of the pair.
- Double line conics: every line is tangent.
- Ideal line: tangent iff the conic is not
  [central](#conic_classes.is_central_conic), e.g. parabolas, parallel line pairs,
  and line pairs containing the ideal line.

Takes an optional `simplifier` callback that simplifies the tangency polynomial
before it gets compared to zero. Returns `None` if the result is undecidable.

*Formula*: `lᵀ·adj(C)·l = 0`, i.e. the line is on the dual conic.

<a id="incidence.is_inside"></a>

#### is\_inside

```python
def is_inside(
    conic: Conic, point: Point, *, simplifier: Simplifier = expand
) -> bool | None
```

([source](../src/lib/incidence.py#L98))

Tells whether a point is inside a conic.

For non-degenerate conics, a point is inside iff no real tangent of the conic passes
through it.

| conic                                 | inside points                       |
|---------------------------------------|-------------------------------------|
| ellipse, parabola, hyperbola          | points within the curve             |
| imaginary ellipse                     | all points                          |
| parallel lines                        | points between the lines            |
| crossing lines, finite ∪ ideal line   | points where the conic equation > 0 |
| point conic, double line, zero matrix | none                                |

Points on the conic are neither inside nor [outside](#incidence.is_outside).

Assumes a real conic matrix and real point coordinates. Takes an optional
`simplifier` callback that simplifies the sign polynomial before its sign is
determined. Returns `None` if undecidable.

*Formula*: `pointᵀ·(ConicNormFactor(conic)·conic)·point > 0`<br>
*Proof for non-degenerate conics*:
[research/incidence/point_inside_conic.py](../src/research/incidence/point_inside_conic.py)

<a id="incidence.is_outside"></a>

#### is\_outside

```python
def is_outside(
    conic: Conic, point: Point, *, simplifier: Simplifier = expand
) -> bool | None
```

([source](../src/lib/incidence.py#L131))

Tells whether a point is outside a conic.

For non-degenerate conics, a point is outside iff two different real tangents of the
conic pass through it.

| conic                               | outside points                      |
|-------------------------------------|-------------------------------------|
| ellipse, parabola, hyperbola        | points outside the curve ¹          |
| imaginary ellipse                   | none                                |
| parallel lines                      | points outside the strip            |
| crossing lines, finite ∪ ideal line | points where the conic equation < 0 |
| point conic, double line            | all points except the conic itself  |
| zero matrix                         | none                                |

¹ For hyperbolas: the points between the branches, including the center.

Points on the conic are neither [inside](#incidence.is_inside) nor outside.

Assumes a real conic matrix and real point coordinates. Takes an optional
`simplifier` callback that simplifies the sign polynomial before its sign is
determined. Returns `None` if undecidable.

*Formula*: `pointᵀ·(ConicNormFactor(conic)·conic)·point < 0`<br>
*Proof for non-degenerate conics*:
[research/incidence/point_inside_conic.py](../src/research/incidence/point_inside_conic.py)

<a id="incidence.polar_conic_contains_point"></a>

#### polar\_conic\_contains\_point

```python
def polar_conic_contains_point(
    polar_conic: PolarConic, point: Point, *, simplifier: Simplifier = expand
) -> bool | None
```

([source](../src/lib/incidence.py#L167))

Checks if a point lies on a conic that is specified in polar form.

Takes an optional `simplifier` callback that simplifies the incidence polynomial
before it gets compared to zero. Returns `None` if the result is undecidable.

*Formula*:
[research/incidence/polar_conic_point_incidence.py](../src/research/incidence/polar_conic_point_incidence.py)

<a id="incidence.is_inside_polar_conic"></a>

#### is\_inside\_polar\_conic

```python
def is_inside_polar_conic(
    polar_conic: PolarConic, point: Point, *, simplifier: Simplifier = expand
) -> bool | None
```

([source](../src/lib/incidence.py#L184))

Tells whether a point is [inside](#incidence.is_inside) a conic that is specified
in polar form.

The point is inside iff its preimage under the polar matrix is inside the unit
circle. Degenerate polar conics, i.e. ones with a singular matrix, have no inside
points.

Assumes a real polar matrix and a real point. Takes an optional `simplifier`
callback that simplifies the sign polynomial before its sign is determined. Returns
`None` if undecidable.

*Formula*: `det(polar_conic) ≠ 0` and `w² > u² + v²`, where
`[u, v, w]ᵀ = adj(polar_conic)·point` is the point's preimage under the polar
matrix, up to scale.<br>
*Proof*:
[research/incidence/point_inside_polar_conic.py](../src/research/incidence/point_inside_polar_conic.py)

<a id="incidence.is_outside_polar_conic"></a>

#### is\_outside\_polar\_conic

```python
def is_outside_polar_conic(
    polar_conic: PolarConic, point: Point, *, simplifier: Simplifier = expand
) -> bool | None
```

([source](../src/lib/incidence.py#L215))

Tells whether a point is [outside](#incidence.is_outside) a conic that is
specified in polar form.

The point is outside iff its preimage under the polar matrix is outside the unit
circle. Degenerate polar conics, i.e. ones with a singular matrix, have no outside
points.

Assumes a real polar matrix and a real point. Takes an optional `simplifier`
callback that simplifies the sign polynomial before its sign is determined. Returns
`None` if undecidable.

*Formula*: `det(polar_conic) ≠ 0` and `w² < u² + v²`, where
`[u, v, w]ᵀ = adj(polar_conic)·point` is the point's preimage under the polar
matrix, up to scale.<br>
*Proof*:
[research/incidence/point_inside_polar_conic.py](../src/research/incidence/point_inside_polar_conic.py)

<a id="incidence.are_collinear"></a>

#### are\_collinear

```python
def are_collinear(
    points: Sequence[Point[Complex]], *, simplifier: Simplifier = expand
) -> bool | None
```

([source](../src/lib/incidence.py#L254))

Tells whether n points are collinear.

Takes an optional `simplifier` callback that simplifies the collinearity polynomial
before it gets compared to zero. Returns `None` if undecidable.

<a id="incidence.are_concurrent"></a>

#### are\_concurrent

```python
def are_concurrent(
    lines: Sequence[Line[Complex]], *, simplifier: Simplifier = expand
) -> bool | None
```

([source](../src/lib/incidence.py#L271))

Tells whether n lines are concurrent, i.e. go through the same point.

Takes an optional callback that simplifies the concurrence polynomial before it gets
compared to zero. Returns `None` if undecidable.

Leverages the projective point-line duality, and uses the collinearity formula
described at <https://en.wikipedia.org/wiki/Incidence_(geometry)#Collinearity>

<a id="incidence.are_on_same_conic"></a>

#### are\_on\_same\_conic

```python
def are_on_same_conic(
    points: Sequence[Point[Complex]], *, simplifier: Simplifier = expand
) -> bool | None
```

([source](../src/lib/incidence.py#L290))

Tells whether up to 6 points lie on the same conic section.

Takes an optional `simplifier` callback that simplifies the incidence polynomial
before it gets compared to zero. Returns `None` if undecidable.

*Formula*: Jürgen Richter-Gebert, Perspectives on Projective Geometry, section 10.2
(Conics and Cross-Ratios)

*Research*:
[research/incidence/conconicity.py](../src/research/incidence/conconicity.py)

<a id="incidence.are_cocircular"></a>

#### are\_cocircular

```python
def are_cocircular(
    points: Sequence[Point[Complex]], *, simplifier: Simplifier = expand
) -> bool | None
```

([source](../src/lib/incidence.py#L319))

Tells whether n points lie on the same circle.

Note that four collinear points, as well as three collinear points and an arbitrary
ideal point are also considered cocircular.

Takes an optional `simplifier` callback that simplifies the cocircularity
determinant before it gets compared to zero. Returns `None` if undecidable.

*Formula*: [Measuring cocircularity in a point set](
https://upcommons.upc.edu/entities/publication/2001f976-4a50-4415-a706-79bbb2ca40bc)<br>
*Own research*:
[research/incidence/cocircularity.py](../src/research/incidence/cocircularity.py)

<a id="intersection"></a>

# intersection

<a id="intersection.line_x_line"></a>

## line\_x\_line

```python
def line_x_line[F: Real | Complex](line1: Line[F], line2: Line[F]) -> PointVector[F]
```

([source](../src/lib/intersection.py#L17))

Computes the intersection of two lines.

Returns an ideal point if the lines are parallel, or `[0, 0, 0]ᵀ` if they coincide.

<a id="intersection.conic_x_line"></a>

#### conic\_x\_line

```python
def conic_x_line(
    conic: Conic[Complex], line: Line[Complex]
) -> tuple[
    PointVector[Complex] | PivotColumn, PointVector[Complex] | TransposedPivotRow
]
```

([source](../src/lib/intersection.py#L25))

Intersects a conic with a line. Returns two points.

Special cases:
- The intersection points coincide if the line is tangent to the conic.
- They are complex conjugates if the line doesn't intersect the conic at a real
  point.
- May return unevaluated `MatrixExpr`s for symbolic conics or lines, when none of
  the intersection matrix elements can be proven non-zero.
- Returns two `[0, 0, 0]ᵀ` vectors if the conic contains the entire line.

*Algorithm*: Jürgen Richter-Gebert, Perspectives on Projective Geometry, section
11.3

<a id="transform"></a>

# transform

<a id="transform.transform_point"></a>

#### transform\_point

```python
def transform_point(point: Point, transformation: Transformation) -> PointVector
```

([source](../src/lib/transform.py#L22))

Applies a projective transformation to a projective point.

Returns a 3D column vector even if the input point is specified with only two
coordinates.

<a id="transform.transform_line"></a>

#### transform\_line

```python
def transform_line(line: Line, transformation: Transformation) -> Line
```

([source](../src/lib/transform.py#L34))

Applies a projective transformation to a projective line.

<a id="transform.transform_conic"></a>

#### transform\_conic

```python
def transform_conic(conic: Conic, transformation: Transformation) -> Conic
```

([source](../src/lib/transform.py#L39))

Applies a projective transformation to a conic.

<a id="transform.transform_polar_conic"></a>

#### transform\_polar\_conic

```python
def transform_polar_conic(
    polar_conic: PolarConic, transformation: Transformation
) -> PolarConic
```

([source](../src/lib/transform.py#L44))

Applies a projective transformation to a conic in polar representation.

<a id="transform.translate"></a>

#### translate

```python
def translate(by: MatrixBase | Sequence[Real]) -> Transformation
```

([source](../src/lib/transform.py#L51))

Computes the transformation matrix for a 2D translation.

<a id="transform.rotate"></a>

#### rotate

```python
def rotate(angle_radians: Real, around: FinitePoint = ORIGIN) -> Transformation
```

([source](../src/lib/transform.py#L57))

Computes the transformation matrix for a rotation around a point.

<a id="transform.reflect_to_line"></a>

#### reflect\_to\_line

```python
def reflect_to_line(axis: Line) -> Transformation
```

([source](../src/lib/transform.py#L72))

Computes the transformation matrix for a reflection to a line.

Returns a `nan` matrix if `axis` is the ideal line.

*Formula*:
[research/transformation/reflection_matrix.py](../src/research/transformation/reflection_matrix.py)

<a id="transform.scale_xy"></a>

#### scale\_xy

```python
def scale_xy(
    scale_x: Real, scale_y: Real, center: FinitePoint = ORIGIN
) -> Transformation
```

([source](../src/lib/transform.py#L90))

Computes the projective transformation matrix for scaling along the x- and
y-axes.

<a id="transform.scale"></a>

#### scale

```python
def scale(scale: Real, center: FinitePoint = ORIGIN) -> Transformation
```

([source](../src/lib/transform.py#L108))

Computes the projective transformation matrix for a uniform scaling
transformation.

<a id="transform.homography_from_samples"></a>

#### homography\_from\_samples

```python
def homography_from_samples(
    source_points: Sequence[Point], target_points: Sequence[Point]
) -> Transformation
```

([source](../src/lib/transform.py#L115))

Computes the transformation that maps one quadrilateral to another.

Takes 4 projective source and 4 projective target points. Both the source and the
target quadrilaterals must be non-degenerate. Returns a 3x3 projective
transformation matrix.

*Research*:
[research/transformation/homography_from_samples.py](../src/research/transformation/homography_from_samples.py)

<a id="transform_classes"></a>

# transform\_classes

<a id="transform_classes.is_homography"></a>

#### is\_homography

```python
def is_homography(
    transformation: Transformation, *, simplifier: Simplifier = simplify
) -> bool | None
```

([source](../src/lib/transform_classes.py#L10))

Checks whether a transformation matrix represents a homography.

A homography (projective transformation) matrix is a non-singular 3×3 matrix, up to
scale.

The optional `simplifier` is applied to the determinant before comparing it to zero.
If the determinant cannot be decided to be zero or non-zero after simplification,
the function returns `None`.

<a id="transform_classes.is_affine_transform"></a>

#### is\_affine\_transform

```python
def is_affine_transform(
    transformation: Transformation, *, simplifier: Simplifier = simplify
) -> bool | None
```

([source](../src/lib/transform_classes.py#L30))

Checks whether a matrix represents an affine transformation.

An affine transformation is represented (up to scale) by a non-singular 3×3 matrix
whose last row is proportional to (0, 0, 1). Geometrically, affine transformations
preserve parallelism and ratios of distances along a line, but not necessarily
angles or lengths.

The optional `simplifier` is applied to the affinity checking polynomials before
comparing them to zero. If the polynomials cannot be decided to be zero or non-zero
after simplification, the function returns `None`.

<a id="transform_classes.is_similarity"></a>

#### is\_similarity

```python
def is_similarity(
    transformation: Transformation, *, simplifier: Simplifier = simplify
) -> bool | None
```

([source](../src/lib/transform_classes.py#L60))

Checks whether a matrix represents a similarity transformation.

The optional `simplifier` is applied to the similarity checking polynomials before
comparing them to zero. If the polynomials cannot be decided to be zero or non-zero
after simplification, the function returns `None`.

<a id="transform_classes.is_congruence"></a>

#### is\_congruence

```python
def is_congruence(
    transformation: Transformation, *, simplifier: Simplifier = simplify
) -> bool | None
```

([source](../src/lib/transform_classes.py#L86))

Checks whether a matrix represents a congruence transformation.

The optional `simplifier` is applied to the congruence checking polynomials before
comparing them to zero. If the polynomials cannot be decided to be zero or non-zero
after simplification, the function returns `None`.

<a id="transform_classes.is_involution"></a>

#### is\_involution

```python
def is_involution(
    transformation: Transformation, *, simplifier: Simplifier = simplify
) -> bool | None
```

([source](../src/lib/transform_classes.py#L110))

Checks whether applying the transformation twice is the identity.

The optional `simplifier` is applied to the matrix elements before comparing them to
zero. If they cannot be decided to be zero or non-zero after simplification, the
function returns `None`.

