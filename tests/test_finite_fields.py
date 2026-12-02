"""Exact prime field verification using Python, FLINT and GMP."""

import gmpy2
import pytest
from flint import fmpz_mod_ctx

PRIMES = (17, 101, 257)


def test_modular_reduction():
    F = fmpz_mod_ctx(17)

    assert F(17) == F(0)
    assert F(18) == F(1)
    assert F(-1) == F(16)


def test_additive_identity():
    F = fmpz_mod_ctx(17)

    for i in range(17):
        assert F(i) + F(0) == F(i)


def test_multiplicative_identity():
    F = fmpz_mod_ctx(17)

    for i in range(17):
        assert F(i) * F(1) == F(i)


def test_additive_inverse():
    F = fmpz_mod_ctx(17)

    for i in range(17):
        assert F(i) + F(-i) == F(0)


def test_multiplicative_inverse():
    F = fmpz_mod_ctx(17)

    for i in range(1, 17):
        assert F(i) * F(i) ** (-1) == F(1)


def test_known_arithmetic():
    F = fmpz_mod_ctx(17)

    a = F(5)
    b = F(13)

    assert a + b == F(1)
    assert a - b == F(9)
    assert a * b == F(14)
    assert a / b == F(3)
    assert a ** (-1) == F(7)


def test_fermat_little_theorem():
    for p in PRIMES:
        F = fmpz_mod_ctx(p)

        for a in range(1, p):
            assert F(a) ** (p - 1) == F(1)


def test_field_cardinality():
    for p in PRIMES:
        F = fmpz_mod_ctx(p)

        elements = {int(F(i)) for i in range(p)}

        assert len(elements) == p


def test_native_python_exponentiation():
    for p in PRIMES:
        F = fmpz_mod_ctx(p)

        for a in range(p):
            for k in (0, 1, 2, 17, 128, 1024):
                assert int(F(a) ** k) == pow(a, k, p)


def test_gmp_modular_inverse():
    for p in PRIMES:
        F = fmpz_mod_ctx(p)

        for a in range(1, p):
            expected = int(gmpy2.invert(a, p))

            assert int(F(a) ** (-1)) == expected


def test_distributivity():
    F = fmpz_mod_ctx(17)

    for a in range(17):
        for b in range(17):
            for c in range(17):
                x, y, z = F(a), F(b), F(c)

                assert x * (y + z) == x * y + x * z


@pytest.mark.parametrize("p", PRIMES)
def test_cross_engine_arithmetic(p):
    F = fmpz_mod_ctx(p)

    for a in range(p):
        for b in range(p):
            x, y = F(a), F(b)
            ga, gb = gmpy2.mpz(a), gmpy2.mpz(b)

            assert int(x + y) == (a + b) % p
            assert int(x + y) == int((ga + gb) % p)

            assert int(x - y) == (a - b) % p
            assert int(x - y) == int((ga - gb) % p)

            assert int(x * y) == (a * b) % p
            assert int(x * y) == int((ga * gb) % p)

            if b != 0:
                expected = a * pow(b, -1, p) % p

                assert int(x / y) == expected

                assert int(x / y) == int(ga * gmpy2.invert(gb, p) % p)


def test_native_python_zero_inverse():
    with pytest.raises(ValueError):
        pow(0, -1, 17)
