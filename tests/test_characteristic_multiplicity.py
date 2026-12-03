"""Cross-engine verification of characteristic-dependent multiplicities."""

import json
import subprocess
from itertools import product

import pytest
import sympy as sp
from sympy.polys.rings import ring

DOMAINS = (0, 2, 3, 5, 7, 17, 101)
EXPONENTS = (2, 3, 4, 5, 6, 7, 10, 12, 17, 25, 27, 49, 100)

CASES = tuple(product(DOMAINS, EXPONENTS))


def characteristic_decomposition(p, n):
    """Return the prime-to-characteristic exponent and multiplicity."""
    m = n

    if p:
        while m % p == 0:
            m //= p

    return m, n // m


def canonical_coefficient(value, p):
    """Normalize an exact coefficient for cross-engine comparison."""
    if p:
        return str(int(value) % p)

    return str(sp.Rational(value))


def sympy_factorization(p, n):
    """Compute canonical irreducible factors over the coefficient field."""
    t = sp.Symbol("t")
    domain = sp.QQ if p == 0 else sp.GF(p)

    polynomial = sp.Poly(t**n - 1, t, domain=domain)
    unit, factors = polynomial.factor_list()

    reconstructed = sp.Poly(unit, t, domain=domain)
    canonical = []

    for factor, multiplicity in factors:
        assert factor.is_irreducible
        assert factor.LC() == 1

        reconstructed *= factor**multiplicity

        coefficients = [
            canonical_coefficient(
                factor.nth(i),
                p,
            )
            for i in range(factor.degree() + 1)
        ]

        canonical.append([coefficients, int(multiplicity)])

    assert reconstructed == polynomial

    for i, (left, _) in enumerate(factors):
        for right, _ in factors[i + 1 :]:
            assert left.gcd(right).degree() == 0

    return sorted(canonical)


def sympy_power_states(p, n, m, index):
    """Verify nilpotency through sparse polynomial division."""
    domain = sp.QQ if p == 0 else sp.GF(p)
    R, x, y = ring("x,y", domain)

    original = x**n - y**n
    radical = x**m - y**m

    assert radical**index == original

    power = R.one
    states = []

    for k in range(index + 2):
        quotients, remainder = power.div([original])

        assert power == (quotients[0] * original + remainder)

        vanishes = remainder == R.zero

        assert vanishes == (k >= index)

        states.append(vanishes)
        power *= radical

    return states


SAGE_WORKER = r"""
import json
import sys

from sage.all import GF, QQ, PolynomialRing


def canonical_coefficient(value, p):
    if p:
        return str(int(value) % p)

    return str(value)


def ideal_is_subset(left, right):
    return all(g in right for g in left.gens())


cases = json.load(sys.stdin)
results = {}

for p, n in cases:
    field = QQ if p == 0 else GF(p)

    U = PolynomialRing(field, "t")
    t = U.gen()

    polynomial = t**n - 1
    factorization = polynomial.factor()

    reconstructed = U(factorization.unit())
    factors = []

    for factor, multiplicity in factorization:
        assert factor.is_irreducible()
        assert factor.is_monic()

        reconstructed *= factor**multiplicity

        coefficients = [
            canonical_coefficient(
                factor[i],
                p,
            )
            for i in range(factor.degree() + 1)
        ]

        factors.append(
            [coefficients, int(multiplicity)]
        )

    assert reconstructed == polynomial

    native_factors = list(factorization)

    for i, (left, _) in enumerate(native_factors):
        for right, _ in native_factors[i + 1:]:
            assert left.gcd(right).degree() == 0

    square_free = U.one()

    for factor, _ in native_factors:
        square_free *= factor

    m = int(square_free.degree())

    multiplicities = {
        int(multiplicity)
        for _, multiplicity in native_factors
    }

    assert len(multiplicities) == 1

    index = multiplicities.pop()

    R = PolynomialRing(
        field,
        names=("x", "y"),
        order="lex",
    )

    x, y = R.gens()

    I = R.ideal(x**n - y**n)
    J = I.radical()

    radical_generator = x**m - y**m

    assert J == R.ideal(radical_generator)
    assert J.radical() == J
    assert ideal_is_subset(I, J)

    assert J**index == I

    previous = (
        R.ideal(1)
        if index == 1
        else J**(index - 1)
    )

    assert not ideal_is_subset(previous, I)
    assert ideal_is_subset(J**(index + 1), I)

    A = R.quotient(I)
    u = A(radical_generator)

    power = A.one()
    states = []

    for k in range(index + 2):
        vanishes = bool(power == A.zero())

        assert vanishes == (k >= index)

        states.append(vanishes)
        power *= u

    assert u**index == A.zero()
    assert u**(index - 1) != A.zero()

    results[f"{p}:{n}"] = {
        "factors": sorted(factors),
        "radical_degree": m,
        "index": index,
        "reduced": bool(I == J),
        "power_states": states,
    }

print(json.dumps(results, sort_keys=True))
"""


@pytest.fixture(scope="module")
def sage_multiplicity_results():
    """Evaluate all native SageMath cases in one subprocess."""
    completed = subprocess.run(
        ["sage", "-python", "-c", SAGE_WORKER],
        input=json.dumps(CASES),
        capture_output=True,
        text=True,
        timeout=240,
        check=True,
    )

    results = json.loads(completed.stdout)

    assert set(results) == {f"{p}:{n}" for p, n in CASES}

    return results


@pytest.mark.parametrize(
    ("p", "n"),
    CASES,
    ids=[f"char-{p}-exponent-{n}" for p, n in CASES],
)
def test_characteristic_multiplicity_cross_engine(
    p,
    n,
    sage_multiplicity_results,
):
    """Compare factorization, radicals, and nilpotency across engines."""
    m, index = characteristic_decomposition(p, n)

    assert m * index == n

    if p:
        assert m % p != 0

    t = sp.Symbol("t")
    domain = sp.QQ if p == 0 else sp.GF(p)

    original = sp.Poly(t**n - 1, t, domain=domain)
    radical = sp.Poly(t**m - 1, t, domain=domain)

    assert radical**index == original
    assert radical.gcd(radical.diff()).degree() == 0

    factors = sympy_factorization(p, n)

    assert all(multiplicity == index for _, multiplicity in factors)

    radical_degree = sum(len(coefficients) - 1 for coefficients, _ in factors)

    assert radical_degree == m

    states = sympy_power_states(
        p,
        n,
        m,
        index,
    )

    assert states[index - 1] is False
    assert states[index] is True

    expected = {
        "factors": factors,
        "radical_degree": m,
        "index": index,
        "reduced": index == 1,
        "power_states": states,
    }

    assert sage_multiplicity_results[f"{p}:{n}"] == expected
