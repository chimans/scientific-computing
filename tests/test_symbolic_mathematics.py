"""Exact symbolic mathematics verification suite."""

import sympy as sp

x, y = sp.symbols("x y")


# 01. Exact rational arithmetic


def test_exact_rational_arithmetic():
    a = sp.Rational(1, 3)
    b = sp.Rational(1, 6)

    assert a + b == sp.Rational(1, 2)
    assert a * b == sp.Rational(1, 18)
    assert a / b == 2


# 02. Arbitrary precision integers


def test_arbitrary_precision_integers():
    n = sp.Integer(2) ** 256

    assert isinstance(n, sp.Integer)
    assert int(n).bit_length() == 257
    assert n % 17 == 1
    assert sp.sqrt(n) == sp.Integer(2) ** 128
    assert sp.Integer(int(n)) == n


# 03. Symbolic simplification


def test_symbolic_simplification():
    expression = sp.sin(x) ** 2 + sp.cos(x) ** 2

    assert sp.simplify(expression) == 1

    assert sp.cancel((x**2 - 1) / (x - 1)) == x + 1


# 04. Polynomial expansion


def test_polynomial_expansion():
    expression = (x + y) ** 3

    expected = x**3 + 3 * x**2 * y + 3 * x * y**2 + y**3

    assert sp.expand(expression) == expected


# 05. Polynomial factorization


def test_polynomial_factorization():
    polynomial = x**4 - 1

    expected = (x - 1) * (x + 1) * (x**2 + 1)

    assert sp.factor(polynomial) == expected

    assert sp.expand(expected) == polynomial


# 06. Polynomial division


def test_polynomial_division():
    dividend = x**3 - 1
    divisor = x - 1

    quotient, remainder = sp.div(
        dividend,
        divisor,
        x,
    )

    assert quotient == x**2 + x + 1
    assert remainder == 0

    assert sp.expand(divisor * quotient + remainder) == dividend


# 07. Polynomial GCD


def test_polynomial_gcd():
    f = x**3 - x
    g = x**2 - 1

    assert sp.gcd(f, g) == x**2 - 1


# 08. Polynomial roots


def test_polynomial_roots():
    polynomial = x**4 - 1

    roots = sp.roots(polynomial, x)

    expected = {
        -1: 1,
        1: 1,
        -sp.I: 1,
        sp.I: 1,
    }

    assert roots == expected

    for root in roots:
        assert sp.simplify(polynomial.subs(x, root)) == 0


# 09. Algebraic equations


def test_algebraic_equation():
    equation = sp.Eq(x**2 - 5, 0)

    solutions = sp.solve(equation, x)

    assert set(solutions) == {
        -sp.sqrt(5),
        sp.sqrt(5),
    }


# 10. Systems of equations


def test_system_of_equations():
    equations = [
        sp.Eq(2 * x + y, 5),
        sp.Eq(x - y, 1),
    ]

    solution = sp.solve(
        equations,
        (x, y),
    )

    assert solution == {
        x: 2,
        y: 1,
    }


# 11. Differentiation


def test_differentiation():
    expression = x**3 + 2 * x**2 - 5 * x + 7

    derivative = sp.diff(expression, x)

    assert derivative == 3 * x**2 + 4 * x - 5


# 12. Higher-order derivatives


def test_higher_order_derivatives():
    expression = sp.exp(x) * sp.sin(x)

    second_derivative = sp.diff(
        expression,
        x,
        2,
    )

    expected = 2 * sp.exp(x) * sp.cos(x)

    assert sp.simplify(second_derivative - expected) == 0


# 13. Indefinite integration


def test_indefinite_integration():
    expression = 3 * x**2 + 2 * x + 1

    integral = sp.integrate(expression, x)

    assert integral == x**3 + x**2 + x

    assert sp.diff(integral, x) == expression


# 14. Definite integration


def test_definite_integration():
    result = sp.integrate(
        sp.exp(-(x**2)),
        (x, -sp.oo, sp.oo),
    )

    assert result == sp.sqrt(sp.pi)


# 15. Limits


def test_limits():
    assert (
        sp.limit(
            sp.sin(x) / x,
            x,
            0,
        )
        == 1
    )

    assert (
        sp.limit(
            (1 + 1 / x) ** x,
            x,
            sp.oo,
        )
        == sp.E
    )


# 16. Taylor series


def test_taylor_series():
    expansion = sp.series(
        sp.exp(x),
        x,
        0,
        5,
    ).removeO()

    expected = 1 + x + x**2 / 2 + x**3 / 6 + x**4 / 24

    assert sp.expand(expansion - expected) == 0


# 17. Exact matrix operations


def test_exact_matrix_operations():
    a = sp.Matrix(
        [
            [4, 1],
            [1, 3],
        ]
    )

    expected_inverse = sp.Matrix(
        [
            [sp.Rational(3, 11), -sp.Rational(1, 11)],
            [-sp.Rational(1, 11), sp.Rational(4, 11)],
        ]
    )

    assert a.det() == 11
    assert a.inv() == expected_inverse
    assert a * a.inv() == sp.eye(2)


# 18. Symbolic eigenvalues


def test_symbolic_eigenvalues():
    a = sp.Matrix(
        [
            [4, 1],
            [1, 3],
        ]
    )

    expected = {
        (7 - sp.sqrt(5)) / 2: 1,
        (7 + sp.sqrt(5)) / 2: 1,
    }

    assert a.eigenvals() == expected


# 19. Symbolic eigenvectors


def test_symbolic_eigenvectors():
    a = sp.Matrix(
        [
            [4, 1],
            [1, 3],
        ]
    )

    eigenvectors = a.eigenvects()

    assert len(eigenvectors) == 2

    for eigenvalue, multiplicity, vectors in eigenvectors:
        assert multiplicity == 1

        for vector in vectors:
            assert vector != sp.zeros(2, 1)

            residual = a * vector - eigenvalue * vector

            assert residual.applyfunc(sp.simplify) == sp.zeros(2, 1)


# 20. Differential equations


def test_differential_equation():
    f = sp.Function("f")

    equation = sp.Eq(
        sp.diff(f(x), x),
        f(x),
    )

    solution = sp.dsolve(
        equation,
        f(x),
        ics={f(0): 1},
    )

    assert solution == sp.Eq(
        f(x),
        sp.exp(x),
    )

    assert sp.simplify(sp.diff(solution.rhs, x) - solution.rhs) == 0

    assert solution.rhs.subs(x, 0) == 1
