"""Exact algebraic geometry and cross-engine verification."""

import json
import subprocess
from itertools import product

import pytest
import sympy as sp

x, y, z = sp.symbols("x y z")

VARIABLES = (x, y, z)

PRIMES = (2, 3, 5, 7, 17)

DOMAINS = (0, 2, 3, 5, 17)

ORDERS = {
    "lex": "lex",
    "grlex": "deglex",
    "grevlex": "degrevlex",
}

GROEBNER_SYSTEMS = {
    "basic": [
        "x**2-y",
        "x*y-1",
    ],
    "circle": [
        "x**2+y**2-1",
        "x-y",
    ],
    "three_variables": [
        "x-y",
        "y-z",
        "z**2-1",
    ],
    "positive_dimension": [
        "x*y",
        "x*z",
    ],
    "nonlinear": [
        "x**2+y*z-1",
        "y**2+x*z-1",
        "z**2+x*y-1",
    ],
    "unit_ideal": [
        "x",
        "x-1",
    ],
}

AFFINE_SYSTEMS = {
    "parabola": ["y-x**2"],
    "hyperbola": ["x*y-1"],
    "circle": ["x**2+y**2-1"],
    "axes": ["x*y"],
    "two_points": ["x**2-1", "y"],
    "cusp": ["y**2-x**3"],
}


SAGE_WORKER = """
import json
import sys
from itertools import product

from sage.all import GF, QQ, PolynomialRing

payload = json.load(sys.stdin)
results = {}

for case in payload:
    p = case["characteristic"]
    K = QQ if p == 0 else GF(p)

    if case["kind"] == "groebner":
        R = PolynomialRing(
            K,
            names=("x", "y", "z"),
            order=case["order"],
        )

        I = R.ideal([
            R(f) for f in case["polynomials"]
        ])

        basis = []

        for f in I.groebner_basis():
            terms = []

            for exponent, coefficient in f.dict().items():
                if p == 0:
                    value = str(coefficient)
                else:
                    value = str(int(coefficient) % p)

                terms.append([
                    list(map(int, exponent)),
                    value,
                ])

            basis.append(sorted(terms))

        results[case["id"]] = sorted(basis)

    elif case["kind"] == "affine":
        R = PolynomialRing(
            K,
            names=("x", "y"),
        )

        equations = [
            R(f) for f in case["polynomials"]
        ]

        points = []

        for a, b in product(K, repeat=2):
            if all(f(a, b) == 0 for f in equations):
                points.append([int(a), int(b)])

        results[case["id"]] = sorted(points)

    else:
        raise ValueError(case["kind"])

print(json.dumps(results))
"""


def parse_polynomial(expression):
    """Parse an internal polynomial test expression."""
    return sp.sympify(
        expression,
        locals={"x": x, "y": y, "z": z},
    )


def canonical_sympy_basis(basis, characteristic):
    """Serialize exact coefficients and monomial exponents."""
    result = []

    for polynomial in basis.polys:
        terms = []

        for exponent, coefficient in polynomial.terms():
            if characteristic == 0:
                value = str(sp.Rational(coefficient))
            else:
                value = str(int(coefficient) % characteristic)

            terms.append(
                [
                    list(exponent),
                    value,
                ]
            )

        result.append(sorted(terms))

    return sorted(result)


def groebner_id(name, characteristic, order):
    return f"groebner:{name}:{characteristic}:{order}"


def affine_id(name, characteristic):
    return f"affine:{name}:{characteristic}"


@pytest.fixture(scope="module")
def sage_results():
    """Evaluate all cross-engine cases in one Sage process."""
    cases = []

    for name, polynomials in GROEBNER_SYSTEMS.items():
        for characteristic in DOMAINS:
            for order, sage_order in ORDERS.items():
                cases.append(
                    {
                        "id": groebner_id(
                            name,
                            characteristic,
                            order,
                        ),
                        "kind": "groebner",
                        "characteristic": characteristic,
                        "order": sage_order,
                        "polynomials": polynomials,
                    }
                )

    for name, polynomials in AFFINE_SYSTEMS.items():
        for characteristic in PRIMES:
            cases.append(
                {
                    "id": affine_id(name, characteristic),
                    "kind": "affine",
                    "characteristic": characteristic,
                    "polynomials": polynomials,
                }
            )

    completed = subprocess.run(
        ["sage", "-python", "-c", SAGE_WORKER],
        input=json.dumps(cases),
        capture_output=True,
        text=True,
        check=True,
        timeout=120,
    )

    results = json.loads(completed.stdout)

    assert len(cases) == 120
    assert len(results) == 120

    return results


def ideal_basis(*generators):
    return sp.groebner(
        generators,
        x,
        y,
        order="lex",
        domain=sp.QQ,
    )


def member(basis, polynomial):
    return basis.reduce(sp.sympify(polynomial))[1] == 0


def equal_ideals(first, second):
    return all(member(first, f) for f in second.exprs) and all(
        member(second, f) for f in first.exprs
    )


def test_multivariate_coefficients():
    f = sp.Poly(
        3 * x**2 * y + 5 * y * z**3 - 7 * x * z + 11,
        x,
        y,
        z,
        domain=sp.QQ,
    )

    assert f.total_degree() == 4
    assert f.degree(x) == 2
    assert f.degree(y) == 1
    assert f.degree(z) == 3

    assert f.coeff_monomial(x**2 * y) == 3
    assert f.coeff_monomial(y * z**3) == 5
    assert f.coeff_monomial(x * z) == -7
    assert f.coeff_monomial(1) == 11


def test_multivariate_derivatives():
    f = 3 * x**2 * y + 5 * y * z**3 - 7 * x * z + 11

    gradient = [sp.diff(f, variable) for variable in VARIABLES]

    assert gradient == [
        6 * x * y - 7 * z,
        3 * x**2 + 5 * z**3,
        15 * y * z**2 - 7 * x,
    ]

    hessian = sp.hessian(f, VARIABLES)

    expected = sp.Matrix(
        [
            [6 * y, 6 * x, -7],
            [6 * x, 0, 15 * z**2],
            [-7, 15 * z**2, 30 * y * z],
        ]
    )

    assert hessian == expected
    assert hessian == hessian.T


def test_exact_polynomial_evaluation():
    f = 3 * x**2 * y + 5 * y * z**3 - 7 * x * z + 11

    assert f.subs({x: 1, y: 2, z: 3}) == 266
    assert f.subs({x: 0, y: 0, z: 0}) == 11


def test_polynomial_gcd_and_lcm():
    f = (x + y) ** 2 * (x - y)
    g = (x + y) * (x - y) ** 2

    d = sp.gcd(f, g)
    m = sp.lcm(f, g)

    assert sp.expand(d - (x**2 - y**2)) == 0

    assert sp.expand(m - (x**2 - y**2) ** 2) == 0

    assert sp.expand(d * m - f * g) == 0


def test_rational_factorization():
    f = (x + y) ** 3 * (x - y) ** 2

    coefficient, factors = sp.factor_list(f)

    reconstructed = coefficient

    for factor, multiplicity in factors:
        reconstructed *= factor**multiplicity

    assert sp.expand(reconstructed - f) == 0
    assert sorted(n for _, n in factors) == [2, 3]


def test_ideal_membership():
    I = ideal_basis(x - y, y**2 - 1)

    assert member(I, x**2 - 1)
    assert member(I, y**2 - 1)
    assert member(I, x - y)

    assert not member(I, x)
    assert not member(I, 1)


def test_ideal_equality():
    I = ideal_basis(x, y)
    J = ideal_basis(x + y, x - y)

    assert equal_ideals(I, J)


def test_strict_ideal_inclusion():
    I = ideal_basis(x**2, y**2)
    J = ideal_basis(x, y)

    assert all(member(J, f) for f in I.exprs)
    assert not member(I, x)
    assert not equal_ideals(I, J)


def test_ideal_sum():
    I = ideal_basis(x**2, y)
    J = ideal_basis(x, y**2)

    S = ideal_basis(*(I.exprs + J.exprs))

    assert equal_ideals(
        S,
        ideal_basis(x, y),
    )


def test_ideal_product():
    I = ideal_basis(x, y)
    J = ideal_basis(x**2, y**2)

    P = ideal_basis(*[f * g for f, g in product(I.exprs, J.exprs)])

    expected = ideal_basis(
        x**3,
        x**2 * y,
        x * y**2,
        y**3,
    )

    assert equal_ideals(P, expected)


def test_ideal_intersection_by_elimination():
    t = sp.Symbol("t")

    G = sp.groebner(
        [
            t * x**2,
            t * y,
            (1 - t) * x,
            (1 - t) * y**2,
        ],
        t,
        x,
        y,
        order="lex",
        domain=sp.QQ,
    )

    eliminated = [f for f in G.exprs if not f.has(t)]

    actual = ideal_basis(*eliminated)

    expected = ideal_basis(
        x**2,
        x * y,
        y**2,
    )

    assert equal_ideals(actual, expected)


def test_monomial_ideal_powers():
    checks = 0

    for n in range(6):
        I = ideal_basis(*[x**a * y ** (n - a) for a in range(n + 1)])

        for a, b in product(range(7), repeat=2):
            assert member(
                I,
                x**a * y**b,
            ) == (a + b >= n)

            checks += 1

    assert checks == 294


def test_monomial_ideal_quotient():
    I = ideal_basis(x**2, x * y)
    Q = ideal_basis(x, y)

    checks = 0

    for a, b in product(range(7), repeat=2):
        f = x**a * y**b

        assert member(I, f * x) == member(Q, f)

        checks += 1

    assert checks == 49


def test_saturation_by_elimination():
    t = sp.Symbol("t")

    G = sp.groebner(
        [
            x**3 * y**2,
            1 - t * x,
        ],
        t,
        x,
        y,
        order="lex",
        domain=sp.QQ,
    )

    eliminated = [f for f in G.exprs if not f.has(t)]

    actual = ideal_basis(*eliminated)

    assert equal_ideals(
        actual,
        ideal_basis(y**2),
    )


def test_ideal_equality_characteristic_two():
    I = sp.groebner(
        [x + y, x - y],
        x,
        y,
        modulus=2,
    )

    assert member(I, x + y)
    assert not member(I, x)
    assert not member(I, y)


@pytest.mark.parametrize(
    "name",
    tuple(GROEBNER_SYSTEMS),
)
@pytest.mark.parametrize(
    "characteristic",
    DOMAINS,
)
@pytest.mark.parametrize(
    "order",
    tuple(ORDERS),
)
def test_cross_engine_groebner_basis(
    name,
    characteristic,
    order,
    sage_results,
):
    equations = [parse_polynomial(f) for f in GROEBNER_SYSTEMS[name]]

    if characteristic == 0:
        options = {"domain": sp.QQ}
    else:
        options = {"modulus": characteristic}

    basis = sp.groebner(
        equations,
        *VARIABLES,
        order=order,
        **options,
    )

    actual = canonical_sympy_basis(
        basis,
        characteristic,
    )

    expected = sage_results[
        groebner_id(
            name,
            characteristic,
            order,
        )
    ]

    assert actual == expected


@pytest.mark.parametrize(
    "name",
    tuple(AFFINE_SYSTEMS),
)
@pytest.mark.parametrize(
    "characteristic",
    PRIMES,
)
def test_cross_engine_affine_points(
    name,
    characteristic,
    sage_results,
):
    equations = [
        sp.Poly(
            parse_polynomial(f),
            x,
            y,
            modulus=characteristic,
        )
        for f in AFFINE_SYSTEMS[name]
    ]

    actual = sorted(
        [
            [a, b]
            for a, b in product(
                range(characteristic),
                repeat=2,
            )
            if all(f.eval({x: a, y: b}) == 0 for f in equations)
        ]
    )

    expected = sage_results[affine_id(name, characteristic)]

    assert actual == expected
