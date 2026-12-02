import math
import subprocess
from fractions import Fraction

import gmpy2
import pytest
import sympy as sp
from flint import fmpz
from sympy.ntheory.modular import crt

# 01. Arbitrary Precision Arithmetic


def test_arbitrary_precision():
    n = gmpy2.mpz(2) ** 4096

    assert n.bit_length() == 4097
    assert n == 2**4096
    assert int(n) == 2**4096


# 02. Greatest Common Divisor


def test_gcd():
    assert gmpy2.gcd(252, 105) == 21
    assert sp.gcd(252, 105) == 21
    assert math.gcd(252, 105) == 21


# 03. Extended Euclidean Algorithm


def test_extended_euclidean():
    a, b = 252, 105

    d, x, y = gmpy2.gcdext(a, b)

    assert d == 21
    assert a * x + b * y == d


# 04. Least Common Multiple


def test_lcm():
    assert gmpy2.lcm(252, 105) == 1260
    assert sp.ilcm(252, 105) == 1260


# 05. Modular Arithmetic


def test_modular_arithmetic():
    a, b, m = 123, 456, 17

    assert (a + b) % m == 1
    assert (a * b) % m == 5

    assert ((a % m) + (b % m)) % m == (a + b) % m


# 06. Modular Inverse


def test_modular_inverse():
    inverse = gmpy2.invert(17, 3120)

    assert inverse == 2753
    assert (17 * inverse) % 3120 == 1
    assert sp.mod_inverse(17, 3120) == inverse


# 07. Noninvertible Element


def test_noninvertible_element():
    with pytest.raises(ZeroDivisionError):
        gmpy2.invert(6, 12)

    with pytest.raises(ValueError):
        sp.mod_inverse(6, 12)


# 08. Modular Exponentiation


def test_modular_exponentiation():
    result = gmpy2.powmod(7, 12345, 101)

    assert result == 32
    assert result == pow(7, 12345, 101)


# 09. Prime Numbers


def test_primality():
    p = 2**127 - 1

    assert gmpy2.is_prime(p)
    assert sp.isprime(p)
    assert not gmpy2.is_prime(p * 3)
    assert not sp.isprime(p * 3)


# 10. Carmichael Numbers


def test_carmichael_number():
    n = 561

    assert pow(2, n - 1, n) == 1
    assert not gmpy2.is_prime(n)
    assert not sp.isprime(n)


# 11. Next Prime


def test_next_prime():
    assert gmpy2.next_prime(1000) == 1009
    assert sp.nextprime(1000) == 1009


# 12. Integer Factorization


def test_integer_factorization():
    n = 123456789

    expected = {
        3: 2,
        3607: 1,
        3803: 1,
    }

    assert sp.factorint(n) == expected

    factors = {int(p): int(e) for p, e in fmpz(n).factor()}

    assert factors == expected

    reconstructed = math.prod(p**e for p, e in factors.items())

    assert reconstructed == n


# 13. Euler Totient Function


def test_euler_totient():
    assert sp.totient(36) == 12
    assert sp.totient(17) == 16
    assert sp.totient(35) == 24


# 14. Chinese Remainder Theorem


def test_chinese_remainder_theorem():
    moduli = [3, 5, 7]
    residues = [2, 3, 2]

    x, modulus = crt(moduli, residues)

    assert x == 23
    assert modulus == 105

    for m, r in zip(moduli, residues):
        assert x % m == r


# 15. Fermat's Little Theorem


def test_fermat_little_theorem():
    p = 101

    for a in range(1, p):
        assert pow(a, p - 1, p) == 1


# 16. Euler's Theorem


def test_euler_theorem():
    a, n = 7, 40

    assert math.gcd(a, n) == 1
    assert pow(a, int(sp.totient(n)), n) == 1


# 17. Primitive Roots


def test_primitive_root():
    p = 17
    g = 3

    assert sp.is_primitive_root(g, p)

    powers = {pow(g, k, p) for k in range(p - 1)}

    assert powers == set(range(1, p))


# 18. Multiplicative Order


def test_multiplicative_order():
    assert sp.n_order(3, 17) == 16
    assert sp.n_order(2, 7) == 3


# 19. Legendre Symbol


def test_legendre_symbol():
    assert sp.legendre_symbol(4, 7) == 1
    assert sp.legendre_symbol(3, 7) == -1
    assert sp.legendre_symbol(7, 7) == 0

    assert gmpy2.legendre(4, 7) == 1
    assert gmpy2.legendre(3, 7) == -1


# 20. Jacobi Symbol


def test_jacobi_symbol():
    assert sp.jacobi_symbol(2, 15) == 1
    assert gmpy2.jacobi(2, 15) == 1

    assert not sp.is_quad_residue(2, 15)


# 21. Quadratic Residues


def test_quadratic_residues():
    p = 17

    residues = {x**2 % p for x in range(1, p)}

    assert residues == {1, 2, 4, 8, 9, 13, 15, 16}


# 22. Modular Square Roots


def test_modular_square_roots():
    roots = sp.sqrt_mod(4, 17, all_roots=True)

    assert set(roots) == {2, 15}

    for root in roots:
        assert root**2 % 17 == 4


# 23. Continued Fractions


def test_continued_fractions():
    value = sp.Rational(415, 93)

    coefficients = sp.continued_fraction(value)

    assert coefficients == [4, 2, 6, 7]

    reconstructed = sp.continued_fraction_reduce(coefficients)

    assert reconstructed == value
    assert Fraction(415, 93) == Fraction(
        int(reconstructed.p),
        int(reconstructed.q),
    )


# 24. Diophantine Equations


def test_linear_diophantine():
    a, b, c = 15, 21, 6

    d, x, y = gmpy2.gcdext(a, b)

    assert c % d == 0

    scale = c // d

    x0 = x * scale
    y0 = y * scale

    for t in range(-10, 11):
        xt = x0 + (b // d) * t
        yt = y0 - (a // d) * t

        assert a * xt + b * yt == c


# 25. PARI/GP Cross-engine Verification


def test_pari_gp_cross_validation():
    script = """
    print(gcd(252,105));
    print(eulerphi(36));
    print(lift(Mod(17,3120)^(-1)));
    print(lift(Mod(7,101)^12345));
    print(isprime(2^127-1));
    print(znorder(Mod(3,17)));
    quit
    """

    result = subprocess.run(
        ["gp", "-q"],
        input=script,
        text=True,
        capture_output=True,
        check=True,
        timeout=30,
    )

    assert not result.stderr.strip(), result.stderr

    actual = [int(line) for line in result.stdout.splitlines() if line.strip()]

    expected = [
        int(gmpy2.gcd(252, 105)),
        int(sp.totient(36)),
        int(gmpy2.invert(17, 3120)),
        int(gmpy2.powmod(7, 12345, 101)),
        int(sp.isprime(2**127 - 1)),
        int(sp.n_order(3, 17)),
    ]

    assert actual == expected
