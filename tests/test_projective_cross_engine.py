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


# Projective point-set validation

PROJECTIVE_SYSTEMS = {
    "whole_space": ("0",),
    "empty_set": ("1",),
    "line": ("z",),
    "point": ("x", "y"),
    "conic": ("x*z-y**2",),
    "cubic": ("y**2*z-x**3+x*z**2",),
    "two_lines": ("x*y",),
    "three_lines": ("x*y*z",),
    "double_line": ("x**2",),
    "irrelevant_ideal": ("x", "y", "z"),
    "secant": ("x*z-y**2", "x-z"),
    "tangent": ("x*z-y**2", "x"),
    "external": ("x*z-y**2", "x+z"),
    "two_conics": ("x**2-z**2", "y**2-z**2"),
    "coordinate_points": ("x*y", "x*z", "y*z"),
    "nonreduced_point": ("x**2", "y**2"),
}

POINT_SET_CONFIGURATIONS = tuple(
    (p, name) for p in PRIMES for name in PROJECTIVE_SYSTEMS
)


def enumerate_projective_points(p, dimension=2):
    """Enumerate disjoint normalized projective charts."""
    from itertools import product

    coefficient_domain(p)

    if p == 0:
        raise ValueError("A finite prime field is required.")

    if type(dimension) is not int or dimension < 1:
        raise ValueError("A positive integer dimension is required.")

    return {
        (0,) * pivot + (1,) + tail
        for pivot in range(dimension + 1)
        for tail in product(
            range(p),
            repeat=dimension - pivot,
        )
    }


def evaluate_modular_terms(terms, point, p):
    """Evaluate integer polynomial terms using modular arithmetic."""
    result = 0

    for exponents, coefficient in terms:
        value = int(coefficient)

        for coordinate, exponent in zip(
            point,
            exponents,
            strict=True,
        ):
            value = (
                value
                * pow(
                    coordinate,
                    exponent,
                    p,
                )
                % p
            )

        result = (result + value) % p

    return result


def projective_system_polynomials(name, p):
    """Construct exact homogeneous SymPy polynomials."""
    expressions = PROJECTIVE_SYSTEMS[name]

    polynomials = tuple(
        sp.Poly(
            sp.sympify(
                expression,
                locals={"x": X, "y": Y, "z": Z},
            ),
            *VARIABLES,
            domain=coefficient_domain(p),
        )
        for expression in expressions
    )

    assert all(
        polynomial.is_zero or polynomial.is_homogeneous for polynomial in polynomials
    )

    return polynomials


def python_projective_point_set(name, p, candidates):
    """Compute projective zeros using modular term evaluation."""
    polynomials = projective_system_polynomials(name, p)

    terms = tuple(
        canonical_polynomial(polynomial.as_expr(), p) for polynomial in polynomials
    )

    return {
        point
        for point in candidates
        if all(
            evaluate_modular_terms(polynomial, point, p) == 0 for polynomial in terms
        )
    }


def sympy_projective_point_set(name, p, candidates):
    """Compute projective zeros using native SymPy evaluation."""
    polynomials = projective_system_polynomials(name, p)

    return {
        point
        for point in candidates
        if all(
            polynomial.eval(dict(zip(VARIABLES, point, strict=True))) == 0
            for polynomial in polynomials
        )
    }


def projective_cardinality_oracle(name, p):
    """Return known cardinalities for selected projective systems."""
    counts = {
        "whole_space": p**2 + p + 1,
        "empty_set": 0,
        "line": p + 1,
        "point": 1,
        "conic": p + 1,
        "two_lines": 2 * p + 1,
        "three_lines": 3 * p,
        "double_line": p + 1,
        "irrelevant_ideal": 0,
        "secant": 1 if p == 2 else 2,
        "tangent": 1,
        "external": 1 if p == 2 else (2 if p % 4 == 1 else 0),
        "two_conics": 1 if p == 2 else 4,
        "coordinate_points": 3,
        "nonreduced_point": 1,
    }

    return counts.get(name)


SAGE_PROJECTIVE_POINT_WORKER = """
import json
import sys

from sage.all import GF, ProjectiveSpace

payload = json.load(sys.stdin)
results = []
spaces = {}

for case in payload:
    p = case["p"]

    if p not in spaces:
        spaces[p] = ProjectiveSpace(
            GF(p),
            2,
            names=("x", "y", "z"),
        )

    P = spaces[p]
    R = P.coordinate_ring()

    equations = [
        R(expression)
        for expression in case["equations"]
    ]

    scheme = P.subscheme(equations)

    points = []

    for point in scheme.rational_points():
        coordinates = tuple(point)

        pivot = next(
            value for value in coordinates if value
        )

        normalized = [
            int(value / pivot) % p
            for value in coordinates
        ]

        points.append(normalized)

    results.append({
        "id": case["id"],
        "points": sorted(points),
    })

print(json.dumps(results))
"""


@pytest.fixture(scope="module")
def projective_candidates():
    """Cache normalized projective spaces for the prime fields."""
    return {p: enumerate_projective_points(p) for p in PRIMES}


@pytest.fixture(scope="module")
def sage_projective_results():
    """Compute all projective point sets in one Sage process."""
    payload = [
        {
            "id": f"{p}/{name}",
            "p": p,
            "equations": PROJECTIVE_SYSTEMS[name],
        }
        for p, name in POINT_SET_CONFIGURATIONS
    ]

    results = run_sage_worker(
        SAGE_PROJECTIVE_POINT_WORKER,
        payload,
    )

    assert isinstance(results, list)
    assert len(results) == len(payload)

    indexed = {}

    for result in results:
        case_id = result["id"]
        points = result["points"]

        assert case_id not in indexed

        normalized = {tuple(point) for point in points}

        assert len(normalized) == len(points)

        indexed[case_id] = normalized

    assert set(indexed) == {case["id"] for case in payload}

    return indexed


@pytest.mark.parametrize("p", PRIMES)
@pytest.mark.parametrize("dimension", (1, 2, 3))
def test_projective_space_cardinality(p, dimension):
    points = enumerate_projective_points(p, dimension)

    assert len(points) == (p ** (dimension + 1) - 1) // (p - 1)


@pytest.mark.parametrize("p", PRIMES)
def test_projective_candidate_normalization(
    p,
    projective_candidates,
):
    for point in projective_candidates[p]:
        assert normalize_projective(point, p) == point


@pytest.mark.parametrize(
    ("p", "name"),
    POINT_SET_CONFIGURATIONS,
    ids=[f"GF({p})/{name}" for p, name in POINT_SET_CONFIGURATIONS],
)
def test_projective_point_set_cross_engine(
    p,
    name,
    projective_candidates,
    sage_projective_results,
):
    candidates = projective_candidates[p]

    python_points = python_projective_point_set(
        name,
        p,
        candidates,
    )

    sympy_points = sympy_projective_point_set(
        name,
        p,
        candidates,
    )

    sage_points = sage_projective_results[f"{p}/{name}"]

    assert python_points == sympy_points
    assert python_points == sage_points
    assert sage_points <= candidates

    expected = projective_cardinality_oracle(name, p)

    if expected is not None:
        assert len(python_points) == expected


@pytest.mark.parametrize("p", PRIMES)
def test_projective_conic_parametrization(
    p,
    sage_projective_results,
):
    parameters = enumerate_projective_points(p, 1)

    parametrized = {
        normalize_projective(
            (s**2, s * t, t**2),
            p,
        )
        for s, t in parameters
    }

    assert len(parametrized) == p + 1

    assert parametrized == sage_projective_results[f"{p}/conic"]


@pytest.mark.parametrize("p", PRIMES)
def test_projective_reduced_point_set_equality(
    p,
    sage_projective_results,
):
    expected_line = {(0, y, z) for y, z in enumerate_projective_points(p, 1)}

    assert sage_projective_results[f"{p}/double_line"] == expected_line

    assert (
        sage_projective_results[f"{p}/nonreduced_point"]
        == sage_projective_results[f"{p}/point"]
    )


@pytest.mark.parametrize("p", PRIMES)
def test_projective_characteristic_dependent_intersections(
    p,
    sage_projective_results,
):
    expected_secant = {(1, t, 1) for t in range(p) if (t * t - 1) % p == 0}

    expected_external = {(1, t, p - 1) for t in range(p) if (t * t + 1) % p == 0}

    expected_two_conics = {
        (1, t, u)
        for t in range(p)
        for u in range(p)
        if (u * u - 1) % p == 0 and (t * t - u * u) % p == 0
    }

    assert sage_projective_results[f"{p}/secant"] == expected_secant

    assert sage_projective_results[f"{p}/external"] == expected_external

    assert sage_projective_results[f"{p}/tangent"] == {(0, 0, 1)}

    assert sage_projective_results[f"{p}/two_conics"] == expected_two_conics


@pytest.mark.parametrize(
    ("coordinates", "expected"),
    [
        ((2, 4, 6), (1, 2, 3)),
        ((0, -3, 6), (0, 1, -2)),
        ((0, 0, -7), (0, 0, 1)),
        (
            (Fraction(1, 2), Fraction(2, 3), Fraction(-3, 5)),
            (1, Fraction(4, 3), Fraction(-6, 5)),
        ),
        ((2**256, 2**257, 0), (1, 2, 0)),
    ],
)
def test_exact_rational_projective_points(coordinates, expected):
    assert normalize_projective(coordinates, 0) == expected

    for scale in (-7, 3, Fraction(11, 13)):
        scaled = tuple(scale * value for value in coordinates)

        assert normalize_projective(scaled, 0) == expected
