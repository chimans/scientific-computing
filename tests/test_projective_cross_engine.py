"""Cross-engine validation of projective algebraic geometry."""

import json
import subprocess
from fractions import Fraction

import pytest
import sympy as sp

X, Y, Z = sp.symbols("x y z")
VARIABLES = (X, Y, Z)

PRIMES = (2, 3, 5, 7, 17, 101)
DOMAINS = (0, *PRIMES)

ORDERS = {
    "lex": "lex",
    "grlex": "deglex",
    "grevlex": "degrevlex",
}


def coefficient_domain(p):
    """Return an exact SymPy coefficient domain."""
    if type(p) is not int:
        raise ValueError("Characteristic must be an integer.")

    if p == 0:
        return sp.QQ

    if p < 2 or not sp.isprime(p):
        raise ValueError("Characteristic must be zero or prime.")

    return sp.GF(p)


def canonical_polynomial(expression, p):
    """Represent a polynomial using exact sorted terms."""
    polynomial = sp.Poly(
        expression,
        *VARIABLES,
        domain=coefficient_domain(p),
    )

    return sorted(
        [
            list(exponents),
            str(coefficient) if p == 0 else str(int(coefficient) % p),
        ]
        for exponents, coefficient in polynomial.terms()
        if coefficient != 0
    )


def canonical_basis(basis, p):
    """Return an order-independent representation of a basis."""
    return sorted(
        canonical_polynomial(polynomial, p) for polynomial in basis if polynomial != 0
    )


def normalize_projective(coordinates, p):
    """Normalize a nonzero vector by its first nonzero coordinate."""
    coefficient_domain(p)

    if len(coordinates) < 2:
        raise ValueError("At least two coordinates are required.")

    if p == 0:
        if any(type(value) not in (int, Fraction) for value in coordinates):
            raise ValueError("Exact rational coordinates required.")

        values = tuple(Fraction(value) for value in coordinates)
    else:
        if any(type(value) is not int for value in coordinates):
            raise ValueError("Integer coordinates required.")

        values = tuple(value % p for value in coordinates)

    pivot = next((value for value in values if value), None)

    if pivot is None:
        raise ValueError("The zero vector is not a projective point.")

    if p == 0:
        return tuple(value / pivot for value in values)

    inverse = pow(pivot, -1, p)

    return tuple(value * inverse % p for value in values)


def run_sage_worker(worker, payload, timeout=240):
    """Execute a batched SageMath worker with strict JSON transport."""
    process = subprocess.run(
        ["sage", "-python", "-c", worker],
        input=json.dumps(payload),
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )

    if process.returncode != 0:
        raise RuntimeError(
            f"SageMath worker failed ({process.returncode}):\n{process.stderr}"
        )

    try:
        result = json.loads(process.stdout)
    except json.JSONDecodeError as error:
        raise RuntimeError("SageMath worker returned invalid JSON.") from error

    return result


SAGE_POLYNOMIAL_WORKER = """
import json
import sys

from sage.all import GF, QQ, PolynomialRing

payload = json.load(sys.stdin)
results = []

for case in payload:
    p = case["p"]
    K = QQ if p == 0 else GF(p)

    R = PolynomialRing(
        K,
        names=("x", "y", "z"),
        order=case["order"],
    )

    polynomial = R(case["expression"])

    terms = sorted(
        [
            list(map(int, exponents)),
            str(coefficient)
            if p == 0
            else str(int(coefficient) % p),
        ]
        for exponents, coefficient in polynomial.dict().items()
        if coefficient != 0
    )

    results.append({
        "id": case["id"],
        "terms": terms,
    })

print(json.dumps(results))
"""


POLYNOMIAL_CASES = {
    "zero": "0",
    "unit": "1",
    "constant": "-17",
    "monomial": "7*x**4*y**2*z",
    "line": "x+y-z",
    "conic": "x*z-y**2",
    "cubic": "y**2*z-x**3+x*z**2",
    "mixed_degree": "x**3+2*y*z-5",
    "cancellation": "x+y-x-y",
    "characteristic": "2*x+3*y+5*z",
    "large_exponents": "x**1000-y**257+z",
    "large_coefficients": f"{2**256 + 1}*x-101*y",
}


POLYNOMIAL_CONFIGURATIONS = tuple(
    (p, order, name) for p in DOMAINS for order in ORDERS for name in POLYNOMIAL_CASES
)


def polynomial_case_id(p, order, name):
    """Return a stable identifier for a polynomial configuration."""
    field = "QQ" if p == 0 else f"GF({p})"
    return f"{field}/{order}/{name}"


@pytest.fixture(scope="module")
def sage_polynomial_results():
    """Compute all canonical polynomial cases in one Sage process."""
    payload = [
        {
            "id": polynomial_case_id(p, order, name),
            "p": p,
            "order": ORDERS[order],
            "expression": POLYNOMIAL_CASES[name],
        }
        for p, order, name in POLYNOMIAL_CONFIGURATIONS
    ]

    results = run_sage_worker(
        SAGE_POLYNOMIAL_WORKER,
        payload,
    )

    assert isinstance(results, list)
    assert len(results) == len(payload)

    indexed = {result["id"]: result["terms"] for result in results}

    assert len(indexed) == len(payload)
    assert set(indexed) == {case["id"] for case in payload}

    return indexed


@pytest.mark.parametrize(
    ("p", "order", "name"),
    POLYNOMIAL_CONFIGURATIONS,
    ids=[
        polynomial_case_id(p, order, name)
        for p, order, name in POLYNOMIAL_CONFIGURATIONS
    ],
)
def test_canonical_polynomial_cross_engine(
    p,
    order,
    name,
    sage_polynomial_results,
):
    expression = sp.sympify(
        POLYNOMIAL_CASES[name],
        locals={"x": X, "y": Y, "z": Z},
    )

    actual = canonical_polynomial(expression, p)
    case_id = polynomial_case_id(p, order, name)

    assert actual == sage_polynomial_results[case_id]
    assert json.loads(json.dumps(actual)) == actual


def test_canonical_rational_coefficients():
    expression = X / 3 - 7 * Y / 5 + Z / 11

    assert canonical_polynomial(expression, 0) == [
        [[0, 0, 1], "1/11"],
        [[0, 1, 0], "-7/5"],
        [[1, 0, 0], "1/3"],
    ]


def test_canonical_prime_field_residues():
    assert canonical_polynomial(-X + 8 * Y + 5 * Z, 5) == [
        [[0, 1, 0], "3"],
        [[1, 0, 0], "4"],
    ]


def test_canonical_zero_polynomial():
    assert canonical_polynomial(0, 0) == []
    assert canonical_polynomial(5 * X, 5) == []


def test_canonical_basis_order_independence():
    basis = [X**2 - Z**2, Y**2 - Z**2]

    assert canonical_basis(basis, 0) == canonical_basis(
        list(reversed(basis)),
        0,
    )


@pytest.mark.parametrize("p", DOMAINS)
def test_projective_normalization_scaling(p):
    if p == 0:
        original = (0, Fraction(2, 3), Fraction(-5, 7))
        expected = (0, 1, Fraction(-15, 14))

        assert normalize_projective(original, p) == expected

        for scale in (-11, -1, 1, 7, Fraction(3, 5)):
            scaled = tuple(scale * value for value in original)

            assert normalize_projective(scaled, p) == expected
    else:
        original = (0, 1, 3)
        expected = (0, 1, 3 % p)

        assert normalize_projective(original, p) == expected

        for scale in range(1, p):
            scaled = tuple(scale * value for value in original)

            assert normalize_projective(scaled, p) == expected


@pytest.mark.parametrize("p", DOMAINS)
def test_projective_zero_vector_rejection(p):
    with pytest.raises(ValueError, match="zero vector"):
        normalize_projective((0, 0, 0), p)


@pytest.mark.parametrize("p", (-1, 1, 4, 9, 15, 1.5, True))
def test_invalid_characteristic_rejection(p):
    with pytest.raises(ValueError):
        coefficient_domain(p)


@pytest.mark.parametrize(
    ("coordinates", "p"),
    [
        ((), 0),
        ((1,), 0),
        ((1.5, 2), 0),
        ((True, 1), 0),
        ((1.5, 2), 5),
        ((Fraction(1, 2), 1), 5),
        ((False, 1), 5),
        ((5, 10, 15), 5),
    ],
)
def test_invalid_projective_coordinates(coordinates, p):
    with pytest.raises(ValueError):
        normalize_projective(coordinates, p)
