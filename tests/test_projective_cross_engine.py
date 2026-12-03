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


# Projective union and intersection validation

IDEAL_PAIRS = {
    "two_lines": (("x",), ("y",)),
    "line_and_conic": (("z",), ("x*z-y**2",)),
    "secant_and_conic": (("x-z",), ("x*z-y**2",)),
    "tangent_and_conic": (("x",), ("x*z-y**2",)),
    "external_and_conic": (("x+z",), ("x*z-y**2",)),
    "nonreduced_lines": (("x",), ("x**2",)),
    "line_and_point": (("x",), ("x", "y")),
    "zero_ideal": (("0",), ("x",)),
    "unit_ideal": (("1",), ("x",)),
    "coordinate_points": (("x", "y"), ("y", "z")),
    "repeated_components": (("x**2*y",), ("x*y**2",)),
    "identical_ideals": (("x", "y"), ("x", "y")),
}

IDEAL_PAIR_CONFIGURATIONS = tuple((p, name) for p in DOMAINS for name in IDEAL_PAIRS)

POINT_OPERATION_PAIRS = tuple(IDEAL_PAIRS)[:9]

POINT_OPERATION_CONFIGURATIONS = tuple(
    (p, name) for p in PRIMES for name in POINT_OPERATION_PAIRS
)


def ideal_pair_id(p, name):
    """Return a stable ideal-pair identifier."""
    field = "QQ" if p == 0 else f"GF({p})"
    return f"{field}/{name}"


def parse_ideal_generators(expressions, p):
    """Parse homogeneous generators over an exact field."""
    generators = tuple(
        sp.Poly(
            sp.sympify(
                expression,
                locals={"x": X, "y": Y, "z": Z},
            ),
            *VARIABLES,
            domain=coefficient_domain(p),
        ).as_expr()
        for expression in expressions
    )

    assert all(
        polynomial.is_zero or polynomial.is_homogeneous
        for polynomial in (
            sp.Poly(
                generator,
                *VARIABLES,
                domain=coefficient_domain(p),
            )
            for generator in generators
        )
    )

    return generators


def exact_ideal_basis(generators, p):
    """Compute a reduced lexicographic Groebner basis."""
    return sp.groebner(
        generators,
        *VARIABLES,
        domain=coefficient_domain(p),
        order="lex",
    )


def intersect_ideal_generators(left, right, p):
    """Compute an ideal intersection by elimination."""
    t = sp.Dummy("t")

    auxiliary_generators = [t * generator for generator in left] + [
        (1 - t) * generator for generator in right
    ]

    elimination_basis = sp.groebner(
        auxiliary_generators,
        t,
        *VARIABLES,
        domain=coefficient_domain(p),
        order="lex",
    )

    return tuple(
        polynomial for polynomial in elimination_basis if not polynomial.has(t)
    )


def sympy_ideal_operations(left, right, p):
    """Compute exact ideal sums, intersections, and products."""
    return {
        "left": exact_ideal_basis(left, p),
        "right": exact_ideal_basis(right, p),
        "sum": exact_ideal_basis(left + right, p),
        "intersection": exact_ideal_basis(
            intersect_ideal_generators(left, right, p),
            p,
        ),
        "product": exact_ideal_basis(
            [first * second for first in left for second in right],
            p,
        ),
    }


def ideal_basis_is_subset(left, right):
    """Check ideal inclusion using exact normal forms."""
    return all(right.reduce(generator)[1] == 0 for generator in left)


def ideal_operation_point_set(basis, p, candidates):
    """Evaluate an ideal basis at every candidate point."""
    terms = tuple(canonical_polynomial(polynomial, p) for polynomial in basis)

    return {
        point
        for point in candidates
        if all(
            evaluate_modular_terms(polynomial, point, p) == 0 for polynomial in terms
        )
    }


SAGE_IDEAL_OPERATION_WORKER = """
import json
import sys

from sage.all import GF, QQ, PolynomialRing, ProjectiveSpace

payload = json.load(sys.stdin)
results = []
rings = {}
spaces = {}


def canonical_basis(ideal, p):
    basis = ideal.groebner_basis()

    return sorted(
        sorted(
            [
                list(map(int, exponents)),
                str(coefficient)
                if p == 0
                else str(int(coefficient) % p),
            ]
            for exponents, coefficient in polynomial.dict().items()
            if coefficient != 0
        )
        for polynomial in basis
        if polynomial != 0
    )


def projective_points(ideal, space, p):
    ring = space.coordinate_ring()

    equations = [
        ring(str(generator))
        for generator in ideal.gens()
    ]

    scheme = space.subscheme(equations)
    points = []

    for point in scheme.rational_points():
        coordinates = tuple(point)
        pivot = next(value for value in coordinates if value)

        points.append([
            int(value / pivot) % p
            for value in coordinates
        ])

    assert len(points) == len({
        tuple(point) for point in points
    })

    return sorted(points)


for case in payload:
    p = case["p"]

    if p not in rings:
        field = QQ if p == 0 else GF(p)

        rings[p] = PolynomialRing(
            field,
            names=("x", "y", "z"),
            order="lex",
        )

    R = rings[p]

    I = R.ideal([
        R(expression)
        for expression in case["left"]
    ])

    J = R.ideal([
        R(expression)
        for expression in case["right"]
    ])

    operations = {
        "left": I,
        "right": J,
        "sum": I + J,
        "intersection": I.intersection(J),
        "product": I * J,
    }

    assert I + J == J + I
    assert I.intersection(J) == J.intersection(I)
    assert I * J == J * I

    result = {
        "id": case["id"],
        "bases": {
            name: canonical_basis(ideal, p)
            for name, ideal in operations.items()
        },
        "points": {},
    }

    if case["compute_points"]:
        if p not in spaces:
            spaces[p] = ProjectiveSpace(
                GF(p),
                2,
                names=("x", "y", "z"),
            )

        result["points"] = {
            name: projective_points(
                ideal,
                spaces[p],
                p,
            )
            for name, ideal in operations.items()
        }

    results.append(result)

print(json.dumps(results))
"""


@pytest.fixture(scope="module")
def sage_ideal_operation_results():
    """Compute all ideal operations in one SageMath process."""
    payload = [
        {
            "id": ideal_pair_id(p, name),
            "p": p,
            "left": IDEAL_PAIRS[name][0],
            "right": IDEAL_PAIRS[name][1],
            "compute_points": (p != 0 and name in POINT_OPERATION_PAIRS),
        }
        for p, name in IDEAL_PAIR_CONFIGURATIONS
    ]

    results = run_sage_worker(
        SAGE_IDEAL_OPERATION_WORKER,
        payload,
    )

    assert isinstance(results, list)
    assert len(results) == len(payload)

    indexed = {result["id"]: result for result in results}

    assert len(indexed) == len(payload)
    assert set(indexed) == {case["id"] for case in payload}

    return indexed


@pytest.fixture(scope="module")
def sympy_ideal_operation_results():
    """Cache exact SymPy ideal operations."""
    results = {}

    for p, name in IDEAL_PAIR_CONFIGURATIONS:
        left, right = IDEAL_PAIRS[name]

        results[ideal_pair_id(p, name)] = sympy_ideal_operations(
            parse_ideal_generators(left, p),
            parse_ideal_generators(right, p),
            p,
        )

    return results


@pytest.mark.parametrize(
    ("p", "name"),
    IDEAL_PAIR_CONFIGURATIONS,
    ids=[ideal_pair_id(p, name) for p, name in IDEAL_PAIR_CONFIGURATIONS],
)
def test_projective_ideal_operations_cross_engine(
    p,
    name,
    sympy_ideal_operation_results,
    sage_ideal_operation_results,
):
    case_id = ideal_pair_id(p, name)

    actual = sympy_ideal_operation_results[case_id]
    expected = sage_ideal_operation_results[case_id]["bases"]

    for operation in (
        "left",
        "right",
        "sum",
        "intersection",
        "product",
    ):
        assert (
            canonical_basis(
                actual[operation],
                p,
            )
            == expected[operation]
        ), operation

    assert ideal_basis_is_subset(
        actual["product"],
        actual["intersection"],
    )

    assert ideal_basis_is_subset(
        actual["intersection"],
        actual["left"],
    )

    assert ideal_basis_is_subset(
        actual["intersection"],
        actual["right"],
    )

    assert ideal_basis_is_subset(
        actual["left"],
        actual["sum"],
    )

    assert ideal_basis_is_subset(
        actual["right"],
        actual["sum"],
    )


@pytest.mark.parametrize(
    ("p", "name"),
    IDEAL_PAIR_CONFIGURATIONS,
    ids=[ideal_pair_id(p, name) for p, name in IDEAL_PAIR_CONFIGURATIONS],
)
def test_projective_ideal_operation_commutativity(
    p,
    name,
    sympy_ideal_operation_results,
):
    left, right = IDEAL_PAIRS[name]

    reversed_operations = sympy_ideal_operations(
        parse_ideal_generators(right, p),
        parse_ideal_generators(left, p),
        p,
    )

    original = sympy_ideal_operation_results[ideal_pair_id(p, name)]

    for operation in ("sum", "intersection", "product"):
        assert canonical_basis(
            original[operation],
            p,
        ) == canonical_basis(
            reversed_operations[operation],
            p,
        )


@pytest.mark.parametrize(
    ("p", "name"),
    POINT_OPERATION_CONFIGURATIONS,
    ids=[ideal_pair_id(p, name) for p, name in POINT_OPERATION_CONFIGURATIONS],
)
def test_projective_union_intersection_point_sets(
    p,
    name,
    projective_candidates,
    sympy_ideal_operation_results,
    sage_ideal_operation_results,
):
    case_id = ideal_pair_id(p, name)
    candidates = projective_candidates[p]

    operations = sympy_ideal_operation_results[case_id]
    sage_points = sage_ideal_operation_results[case_id]["points"]

    points = {
        operation: ideal_operation_point_set(
            basis,
            p,
            candidates,
        )
        for operation, basis in operations.items()
    }

    assert set(points) == set(sage_points)

    for operation, point_set in points.items():
        expected = {tuple(point) for point in sage_points[operation]}

        assert len(expected) == len(sage_points[operation])
        assert point_set == expected, operation
        assert point_set <= candidates

    left = points["left"]
    right = points["right"]

    assert points["sum"] == left & right
    assert points["intersection"] == left | right
    assert points["product"] == left | right

    assert len(points["intersection"]) == (len(left) + len(right) - len(points["sum"]))


@pytest.mark.parametrize("p", DOMAINS)
def test_projective_nonreduced_ideal_distinction(
    p,
    sympy_ideal_operation_results,
):
    operations = sympy_ideal_operation_results[ideal_pair_id(p, "nonreduced_lines")]

    intersection = operations["intersection"]
    product = operations["product"]

    assert canonical_basis(intersection, p) == (canonical_basis([X**2], p))

    assert canonical_basis(product, p) == (canonical_basis([X**3], p))

    assert ideal_basis_is_subset(product, intersection)
    assert not ideal_basis_is_subset(intersection, product)

    assert intersection.reduce(X)[1] != 0
    assert intersection.reduce(X**2)[1] == 0

    assert product.reduce(X**2)[1] != 0
    assert product.reduce(X**3)[1] == 0


@pytest.mark.parametrize("p", DOMAINS)
def test_projective_zero_unit_ideal_identities(
    p,
    sympy_ideal_operation_results,
):
    zero = sympy_ideal_operation_results[ideal_pair_id(p, "zero_ideal")]

    unit = sympy_ideal_operation_results[ideal_pair_id(p, "unit_ideal")]

    assert canonical_basis(zero["sum"], p) == (canonical_basis([X], p))

    assert canonical_basis(zero["intersection"], p) == []
    assert canonical_basis(zero["product"], p) == []

    assert canonical_basis(unit["sum"], p) == (canonical_basis([1], p))

    assert canonical_basis(unit["intersection"], p) == (canonical_basis([X], p))

    assert canonical_basis(unit["product"], p) == (canonical_basis([X], p))
