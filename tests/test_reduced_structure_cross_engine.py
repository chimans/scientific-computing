"""Exact cross-engine verification of reduced algebraic structures."""

import pytest
import sympy as sp
from test_projective_cross_engine import (
    VARIABLES,
    canonical_basis,
    coefficient_domain,
    run_sage_worker,
)

x, y, z = VARIABLES

DOMAINS = (0, 2, 3, 5, 7, 17, 101)

RADICAL_CASES = {
    "reduced_line": ((x,), (x,), True),
    "double_line": ((x**2,), (x,), False),
    "triple_line": ((x**3,), (x,), False),
    "reduced_union": ((x * y,), (x * y,), True),
    "repeated_components": ((x**2 * y**3,), (x * y,), False),
    "reduced_point": ((x, y), (x, y), True),
    "nonreduced_point": ((x**2, y**2), (x, y), False),
    "tangent_intersection": ((x, y**2), (x, y), False),
    "mixed_nilpotency": ((x**3, y**2), (x, y), False),
    "embedded_component": ((x**2, x * y), (x,), False),
    "zero_ideal": ((0,), (0,), True),
    "unit_ideal": ((1,), (1,), True),
}


def exact_basis(generators, p):
    """Compute an exact reduced lexicographic Groebner basis."""
    return sp.groebner(
        generators,
        *VARIABLES,
        domain=coefficient_domain(p),
        order="lex",
    )


def monomial_radical(generators, p):
    """Compute the radical of a monomial ideal independently."""
    square_free = []

    for generator in generators:
        polynomial = sp.Poly(
            generator,
            *VARIABLES,
            domain=coefficient_domain(p),
        )

        if polynomial.is_zero:
            continue

        terms = polynomial.terms()

        if len(terms) != 1:
            raise ValueError("Monomial radical requires monomial generators.")

        exponents, _ = terms[0]

        monomial = sp.prod(
            variable
            for variable, exponent in zip(VARIABLES, exponents, strict=True)
            if exponent > 0
        )

        square_free.append(monomial)

    return exact_basis(square_free or [0], p)


def radical_case_id(p, name):
    """Return a stable configuration identifier."""
    return f"{p}/{name}"


SAGE_RADICAL_WORKER = """
import json
import sys

from sage.all import GF, QQ, PolynomialRing


def canonical_polynomial(f, p):
    return sorted(
        [
            list(map(int, exponent)),
            str(coefficient)
            if p == 0
            else str(int(coefficient) % p),
        ]
        for exponent, coefficient in f.dict().items()
        if coefficient != 0
    )


def canonical_ideal(ideal, p):
    return sorted(
        canonical_polynomial(f, p)
        for f in ideal.groebner_basis()
        if f != 0
    )


payload = json.load(sys.stdin)
results = []

for case in payload:
    p = case["characteristic"]
    K = QQ if p == 0 else GF(p)

    R = PolynomialRing(
        K,
        names=("x", "y", "z"),
        order="lex",
    )

    I = R.ideal([
        R(expression)
        for expression in case["generators"]
    ])

    J = I.radical()

    results.append({
        "id": case["id"],
        "ideal": canonical_ideal(I, p),
        "radical": canonical_ideal(J, p),
        "contains_original": all(
            f in J for f in I.gens()
        ),
        "idempotent": J.radical() == J,
        "reduced": I == J,
    })

print(json.dumps(results))
"""


@pytest.fixture(scope="module")
def sage_radical_results():
    """Compute all native radicals in one SageMath subprocess."""
    payload = [
        {
            "id": radical_case_id(p, name),
            "characteristic": p,
            "generators": [str(generator) for generator in generators],
        }
        for p in DOMAINS
        for name, (generators, _, _) in RADICAL_CASES.items()
    ]

    results = run_sage_worker(
        SAGE_RADICAL_WORKER,
        payload,
    )

    indexed = {result["id"]: result for result in results}

    assert len(results) == len(indexed) == len(payload)
    assert set(indexed) == {case["id"] for case in payload}

    return indexed


@pytest.mark.parametrize("p", DOMAINS)
@pytest.mark.parametrize("name", tuple(RADICAL_CASES))
def test_radical_ideal_cross_engine(
    p,
    name,
    sage_radical_results,
):
    """Compare native radicals with independent monomial radicals."""
    generators, expected, reduced = RADICAL_CASES[name]

    original = exact_basis(generators, p)
    radical = monomial_radical(generators, p)
    oracle = exact_basis(expected, p)

    original_terms = canonical_basis(original, p)
    radical_terms = canonical_basis(radical, p)
    oracle_terms = canonical_basis(oracle, p)

    native = sage_radical_results[radical_case_id(p, name)]

    assert radical_terms == oracle_terms
    assert native["ideal"] == original_terms
    assert native["radical"] == radical_terms

    assert native["contains_original"] is True
    assert native["idempotent"] is True
    assert native["reduced"] is reduced

    assert all(
        radical.reduce(sp.sympify(generator))[1] == 0 for generator in generators
    )

    second_radical = monomial_radical(radical, p)

    assert canonical_basis(second_radical, p) == radical_terms

    assert (original_terms == radical_terms) is reduced


@pytest.mark.parametrize("p", DOMAINS)
def test_monomial_radical_rejects_nonmonomial_input(p):
    """Reject inputs outside the supported mathematical domain."""
    with pytest.raises(
        ValueError,
        match="monomial generators",
    ):
        monomial_radical([x + y], p)


@pytest.mark.parametrize("p", DOMAINS)
def test_monomial_radical_redundant_generators(p):
    """Verify radical invariance under redundant generators."""
    first = monomial_radical(
        [x**3, x**2 * y, x**4 * z],
        p,
    )

    second = exact_basis([x], p)

    assert canonical_basis(first, p) == canonical_basis(second, p)


# Reduced quotient ring verification.

QUOTIENT_RING_CASES = {
    "reduced_line": (True, True),
    "double_line": (False, False),
    "triple_line": (False, False),
    "reduced_union": (True, False),
    "repeated_components": (False, False),
    "reduced_point": (True, True),
    "nonreduced_point": (False, False),
    "tangent_intersection": (False, False),
    "mixed_nilpotency": (False, False),
    "embedded_component": (False, False),
    "zero_ideal": (True, True),
    "unit_ideal": (True, False),
}

QUOTIENT_ZERO_DIVISORS = {
    "double_line": (x, x),
    "triple_line": (x, x**2),
    "reduced_union": (x, y),
    "repeated_components": (x**2, y**3),
    "nonreduced_point": (x, x),
    "tangent_intersection": (y, y),
    "mixed_nilpotency": (x, x**2),
    "embedded_component": (x, y),
}


SAGE_QUOTIENT_WORKER = """
import json
import sys

from sage.all import GF, QQ, PolynomialRing


def canonical_remainder(f, p):
    if f == 0:
        return []

    return [
        sorted(
            [
                list(map(int, exponent)),
                str(coefficient)
                if p == 0
                else str(int(coefficient) % p),
            ]
            for exponent, coefficient in f.dict().items()
            if coefficient != 0
        )
    ]


payload = json.load(sys.stdin)
results = []

for case in payload:
    p = case["characteristic"]
    K = QQ if p == 0 else GF(p)

    R = PolynomialRing(
        K,
        names=("x", "y", "z"),
        order="lex",
    )

    I = R.ideal([
        R(expression)
        for expression in case["generators"]
    ])

    A = R.quotient(I)

    zero_ring = A.one() == A.zero()

    reduced = I.radical() == I
    domain = not zero_ring and I.is_prime()

    queries = [
        R(expression)
        for expression in case["queries"]
    ]

    remainders = [
        canonical_remainder(I.reduce(f), p)
        for f in queries
    ]

    kernel = [
        bool(A(f) == A.zero())
        for f in queries
    ]

    f = R(case["left"])
    g = R(case["right"])

    addition_preserved = (
        A(f + g) == A(f) + A(g)
    )

    multiplication_preserved = (
        A(f * g) == A(f) * A(g)
    )

    identity_preserved = A(R.one()) == A.one()

    generators_in_kernel = all(
        A(h) == A.zero()
        for h in I.gens()
    )

    witness = case["zero_divisors"]

    if witness is None:
        zero_divisor_verified = None
    else:
        a, b = [A(R(expression)) for expression in witness]

        zero_divisor_verified = (
            a != A.zero()
            and b != A.zero()
            and a * b == A.zero()
        )

    results.append({
        "id": case["id"],
        "reduced": bool(reduced),
        "domain": bool(domain),
        "zero_ring": bool(zero_ring),
        "remainders": remainders,
        "kernel": kernel,
        "addition_preserved": bool(addition_preserved),
        "multiplication_preserved": bool(multiplication_preserved),
        "identity_preserved": bool(identity_preserved),
        "generators_in_kernel": bool(generators_in_kernel),
        "zero_divisor_verified": zero_divisor_verified,
    })

print(json.dumps(results))
"""


def quotient_queries(generators):
    """Return exact quotient representatives and kernel candidates."""
    return [
        sp.Integer(0),
        sp.Integer(1),
        x,
        y,
        z,
        x**2,
        y**2,
        z**2,
        x * y,
        x * z,
        y * z,
        x**3,
        y**3,
        x + y + z,
        x**2 + y**2 + z**2,
        x**2 * y**3,
        x**3 + y**2 + z,
        *map(sp.sympify, generators),
        sum(
            (x + (index + 1) * y + z**2) * generator
            for index, generator in enumerate(generators)
        ),
    ]


@pytest.fixture(scope="module")
def sage_quotient_results():
    """Evaluate native quotient rings in one batched SageMath worker."""
    payload = []

    for p in DOMAINS:
        for name in QUOTIENT_RING_CASES:
            generators = RADICAL_CASES[name][0]
            witness = QUOTIENT_ZERO_DIVISORS.get(name)

            payload.append(
                {
                    "id": radical_case_id(p, name),
                    "characteristic": p,
                    "generators": [str(generator) for generator in generators],
                    "queries": [str(query) for query in quotient_queries(generators)],
                    "left": str(x**2 + 2 * y + z),
                    "right": str(x * y - z**2 + 1),
                    "zero_divisors": (
                        [str(value) for value in witness]
                        if witness is not None
                        else None
                    ),
                }
            )

    results = run_sage_worker(
        SAGE_QUOTIENT_WORKER,
        payload,
    )

    indexed = {result["id"]: result for result in results}

    assert len(results) == len(indexed) == len(payload)
    assert set(indexed) == {case["id"] for case in payload}

    return indexed


@pytest.mark.parametrize("p", DOMAINS)
@pytest.mark.parametrize("name", tuple(QUOTIENT_RING_CASES))
def test_reduced_quotient_ring_cross_engine(
    p,
    name,
    sage_quotient_results,
):
    """Verify quotient classification and exact normal forms."""
    generators = RADICAL_CASES[name][0]
    expected_reduced, expected_domain = QUOTIENT_RING_CASES[name]

    basis = exact_basis(generators, p)
    radical = monomial_radical(generators, p)

    native = sage_quotient_results[radical_case_id(p, name)]

    def normal_form(expression):
        """Return the exact quotient representative."""
        return basis.reduce(sp.sympify(expression))[1]

    reduced = canonical_basis(basis, p) == canonical_basis(radical, p)

    zero_ring = normal_form(1) == 0

    # A proper monomial ideal is prime exactly when its
    # reduced basis consists only of individual variables.
    domain = not zero_ring and all(
        polynomial in VARIABLES for polynomial in basis if polynomial != 0
    )

    assert reduced is expected_reduced
    assert domain is expected_domain

    assert native["reduced"] is expected_reduced
    assert native["domain"] is expected_domain
    assert native["zero_ring"] == zero_ring

    assert zero_ring == (name == "unit_ideal")

    queries = quotient_queries(generators)

    remainders = [normal_form(query) for query in queries]

    assert native["remainders"] == [
        canonical_basis([remainder], p) for remainder in remainders
    ]

    assert native["kernel"] == [remainder == 0 for remainder in remainders]

    assert all(normal_form(generator) == 0 for generator in generators)

    assert native["generators_in_kernel"] is True

    f = x**2 + 2 * y + z
    g = x * y - z**2 + 1

    assert normal_form(f + g) == normal_form(normal_form(f) + normal_form(g))

    assert normal_form(f * g) == normal_form(normal_form(f) * normal_form(g))

    assert native["addition_preserved"] is True
    assert native["multiplication_preserved"] is True
    assert native["identity_preserved"] is True

    witness = QUOTIENT_ZERO_DIVISORS.get(name)

    if witness is not None:
        a, b = witness

        assert normal_form(a) != 0
        assert normal_form(b) != 0
        assert normal_form(a * b) == 0

        assert native["zero_divisor_verified"] is True
    else:
        assert native["zero_divisor_verified"] is None


# Nilpotent elements and nilradical verification.

NILPOTENCY_CASES = {
    "reduced_line": (1, ((x, 1), (y, None))),
    "double_line": (2, ((x, 2), (y, None))),
    "triple_line": (3, ((x, 3), (x**2, 2))),
    "reduced_union": (1, ((x * y, 1), (x, None))),
    "repeated_components": (3, ((x * y, 3), (x, None))),
    "reduced_point": (1, ((x, 1), (z, None))),
    "nonreduced_point": (3, ((x, 2), (y, 2), (x * y, 2))),
    "tangent_intersection": (2, ((x, 1), (y, 2))),
    "mixed_nilpotency": (4, ((x, 3), (y, 2), (x * y, 2))),
    "embedded_component": (2, ((x, 2), (y, None))),
    "zero_ideal": (1, ((sp.Integer(0), 1), (x, None))),
    "unit_ideal": (1, ((sp.Integer(1), 1), (x, 1))),
}

NILPOTENCY_POWER_BOUND = 8


SAGE_NILPOTENCY_WORKER = """
import json
import sys

from sage.all import GF, QQ, PolynomialRing


payload = json.load(sys.stdin)
results = []

for case in payload:
    p = case["characteristic"]
    K = QQ if p == 0 else GF(p)

    R = PolynomialRing(
        K,
        names=("x", "y", "z"),
        order="lex",
    )

    I = R.ideal([
        R(expression)
        for expression in case["generators"]
    ])

    A = R.quotient(I)
    J = I.radical()

    bound = case["bound"]

    element_results = []

    for expression in case["elements"]:
        f = R(expression)
        a = A(f)

        powers = [
            bool(a**n == A.zero())
            for n in range(1, bound + 1)
        ]

        index = next(
            (
                n
                for n, vanishes in enumerate(powers, 1)
                if vanishes
            ),
            None,
        )

        element_results.append({
            "nilpotent": bool(f in J),
            "index": index,
            "powers": powers,
        })

    ideal_powers = [
        bool(J**n <= I)
        for n in range(1, bound + 1)
    ]

    ideal_index = next(
        (
            n
            for n, vanishes in enumerate(ideal_powers, 1)
            if vanishes
        ),
        None,
    )

    results.append({
        "id": case["id"],
        "elements": element_results,
        "ideal_powers": ideal_powers,
        "ideal_index": ideal_index,
        "reduced": I == J,
    })

print(json.dumps(results))
"""


@pytest.fixture(scope="module")
def sage_nilpotency_results():
    """Evaluate native quotient powers and nilradical powers."""
    payload = []

    for p in DOMAINS:
        for name, (_, elements) in NILPOTENCY_CASES.items():
            generators = RADICAL_CASES[name][0]

            payload.append(
                {
                    "id": radical_case_id(p, name),
                    "characteristic": p,
                    "generators": [str(generator) for generator in generators],
                    "elements": [str(element) for element, _ in elements],
                    "bound": NILPOTENCY_POWER_BOUND,
                }
            )

    results = run_sage_worker(
        SAGE_NILPOTENCY_WORKER,
        payload,
    )

    indexed = {result["id"]: result for result in results}

    assert len(results) == len(indexed) == len(payload)
    assert set(indexed) == {case["id"] for case in payload}

    return indexed


@pytest.mark.parametrize("p", DOMAINS)
@pytest.mark.parametrize("name", tuple(NILPOTENCY_CASES))
def test_nilpotency_cross_engine(
    p,
    name,
    sage_nilpotency_results,
):
    """Verify element and nilradical nilpotency indices."""
    generators = RADICAL_CASES[name][0]

    expected_ideal_index, elements = NILPOTENCY_CASES[name]

    basis = exact_basis(generators, p)
    radical = monomial_radical(generators, p)

    native = sage_nilpotency_results[radical_case_id(p, name)]

    def normal_form(expression):
        """Return the exact representative modulo the ideal."""
        return basis.reduce(sp.sympify(expression))[1]

    assert len(native["elements"]) == len(elements)

    for (element, expected_index), result in zip(
        elements,
        native["elements"],
        strict=True,
    ):
        element = sp.sympify(element)

        nilpotent = radical.reduce(element)[1] == 0

        powers = [
            normal_form(element**n) == 0
            for n in range(
                1,
                NILPOTENCY_POWER_BOUND + 1,
            )
        ]

        index = next(
            (n for n, vanishes in enumerate(powers, 1) if vanishes),
            None,
        )

        assert nilpotent == (expected_index is not None)
        assert index == expected_index

        assert result["nilpotent"] == nilpotent
        assert result["index"] == expected_index
        assert result["powers"] == powers

        if expected_index is not None:
            assert normal_form(element**expected_index) == 0

            if expected_index > 1:
                assert normal_form(element ** (expected_index - 1)) != 0

    # Generate powers of the radical ideal independently.
    radical_generators = [generator for generator in radical if generator != 0] or [
        sp.Integer(0)
    ]

    current = [sp.Integer(1)]
    ideal_powers = []

    for _ in range(NILPOTENCY_POWER_BOUND):
        current = list(
            exact_basis(
                [f * g for f in current for g in radical_generators],
                p,
            )
        ) or [sp.Integer(0)]

        contained = all(normal_form(generator) == 0 for generator in current)

        ideal_powers.append(contained)

    ideal_index = next(
        (n for n, vanishes in enumerate(ideal_powers, 1) if vanishes),
        None,
    )

    assert ideal_index == expected_ideal_index
    assert native["ideal_index"] == expected_ideal_index
    assert native["ideal_powers"] == ideal_powers

    assert native["reduced"] == (expected_ideal_index == 1)

    assert all(ideal_powers[expected_ideal_index - 1 :])
