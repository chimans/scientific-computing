"""Exact finite field and extension field verification."""

import unittest
from itertools import product

from sage.all import GF, PolynomialRing

EXTENSIONS = (
    (2, 8),
    (3, 4),
    (5, 4),
    (7, 2),
)


def aes_field():
    R = PolynomialRing(GF(2), "x")
    x = R.gen()

    return GF(
        256,
        "a",
        modulus=x**8 + x**4 + x**3 + x + 1,
    )


def from_byte(F, value):
    a = F.gen()

    return sum(
        (F((value >> i) & 1) * a**i for i in range(8)),
        F(0),
    )


def to_byte(element):
    return sum(int(c) << i for i, c in enumerate(element.polynomial().list()))


def gf_multiply(u, v):
    result = 0

    while v:
        if v & 1:
            result ^= u

        v >>= 1
        u <<= 1

        if u & 0x100:
            u ^= 0x11B

    return result


class TestPrimeFields(unittest.TestCase):
    def test_field_structure(self):
        for p in (2, 3, 5, 17, 101, 257):
            F = GF(p)

            self.assertTrue(F.is_field())
            self.assertEqual(F.order(), p)
            self.assertEqual(F.characteristic(), p)
            self.assertEqual(F.degree(), 1)

    def test_field_axioms(self):
        F = GF(17)
        elements = list(F)

        for a in elements:
            self.assertEqual(a + F.zero(), a)
            self.assertEqual(a * F.one(), a)
            self.assertEqual(a + (-a), F.zero())

            if a != 0:
                self.assertEqual(a * a ** (-1), F.one())

        for a, b, c in product(elements, repeat=3):
            self.assertEqual(a + b, b + a)
            self.assertEqual(a * b, b * a)

            self.assertEqual(
                (a + b) + c,
                a + (b + c),
            )

            self.assertEqual(
                (a * b) * c,
                a * (b * c),
            )

            self.assertEqual(
                a * (b + c),
                a * b + a * c,
            )

    def test_multiplicative_group(self):
        F = GF(17)
        g = F(3)

        self.assertEqual(g.multiplicative_order(), 16)

        self.assertEqual(
            {g**k for k in range(16)},
            {x for x in F if x != 0},
        )

    def test_native_python_cross_validation(self):
        for p in (17, 101, 257):
            F = GF(p)

            for a in range(p):
                for b in range(p):
                    x, y = F(a), F(b)

                    self.assertEqual(int(x + y), (a + b) % p)
                    self.assertEqual(int(x - y), (a - b) % p)
                    self.assertEqual(int(x * y), (a * b) % p)

                    if b != 0:
                        self.assertEqual(
                            int(x / y),
                            a * pow(b, -1, p) % p,
                        )


class TestExtensionFields(unittest.TestCase):
    def test_extension_structure(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")

            self.assertEqual(F.order(), p**n)
            self.assertEqual(F.characteristic(), p)
            self.assertEqual(F.degree(), n)
            self.assertTrue(F.is_field())

    def test_defining_polynomial(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")

            self.assertTrue(F.modulus().is_irreducible())
            self.assertEqual(F.modulus()(F.gen()), 0)

    def test_extension_cardinality(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")

            self.assertEqual(len(set(F)), p**n)

    def test_extension_inverses(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")

            for a in F:
                if a != 0:
                    self.assertEqual(a * a ** (-1), F.one())

    def test_finite_field_identity(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")

            for a in F:
                self.assertEqual(a ** (p**n), a)


class TestPolynomialStructure(unittest.TestCase):
    def test_irreducible_polynomials(self):
        R = PolynomialRing(GF(2), "x")
        x = R.gen()

        cases = (
            (x**2 + x + 1, True),
            (x**2 + 1, False),
            (x**3 + x + 1, True),
            (x**4 + x + 1, True),
            (x**4 + x**2 + 1, False),
            (x**8 + x**4 + x**3 + x + 1, True),
        )

        for f, expected in cases:
            self.assertEqual(f.is_irreducible(), expected)

    def test_irreducible_quotient(self):
        R = PolynomialRing(GF(2), "x")
        x = R.gen()

        F = GF(4, "a", modulus=x**2 + x + 1)
        a = F.gen()

        self.assertTrue(F.is_field())
        self.assertEqual(a**2 + a + 1, 0)
        self.assertEqual(a**3, 1)

    def test_reducible_quotient(self):
        R = PolynomialRing(GF(2), "x")
        x = R.gen()

        Q = R.quotient(x**2 + 1, "b")
        u = Q.gen() + 1

        self.assertNotEqual(u, 0)
        self.assertEqual(u**2, 0)


class TestGaloisStructure(unittest.TestCase):
    def test_frobenius_automorphism(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")
            a = F.gen()

            for x in F:
                self.assertEqual(
                    (x + a) ** p,
                    x**p + a**p,
                )

                self.assertEqual(
                    (x * a) ** p,
                    x**p * a**p,
                )

            self.assertEqual(
                len({x**p for x in F}),
                p**n,
            )

    def test_frobenius_order(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")
            a = F.gen()

            self.assertEqual(a ** (p**n), a)

            self.assertEqual(
                len({a ** (p**k) for k in range(n)}),
                n,
            )

    def test_frobenius_fixed_field(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")

            fixed = {x for x in F if x**p == x}

            self.assertEqual(
                fixed,
                {F(i) for i in range(p)},
            )

    def test_trace_formula(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")

            for x in F:
                trace = sum(
                    (x ** (p**i) for i in range(n)),
                    F(0),
                )

                self.assertEqual(trace, F(x.trace()))
                self.assertEqual(trace**p, trace)

    def test_trace_linearity(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")
            a = F.gen()

            for x in F:
                self.assertEqual(
                    (x + a).trace(),
                    x.trace() + a.trace(),
                )

                for c in range(p):
                    self.assertEqual(
                        (F(c) * x).trace(),
                        c * x.trace(),
                    )

    def test_trace_kernel(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")

            image = {x.trace() for x in F}
            kernel = {x for x in F if x.trace() == 0}

            self.assertEqual(len(image), p)
            self.assertEqual(len(kernel), p ** (n - 1))

    def test_norm_formula(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")
            exponent = (p**n - 1) // (p - 1)

            for x in F:
                self.assertEqual(
                    x**exponent,
                    F(x.norm()),
                )

    def test_norm_multiplicativity(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")
            a = F.gen()

            for x in F:
                self.assertEqual(
                    (x * a).norm(),
                    x.norm() * a.norm(),
                )

    def test_norm_kernel(self):
        for p, n in EXTENSIONS:
            F = GF(p**n, "a")

            image = {x.norm() for x in F if x != 0}

            kernel = {x for x in F if x != 0 and x.norm() == 1}

            self.assertEqual(len(image), p - 1)

            self.assertEqual(
                len(kernel),
                (p**n - 1) // (p - 1),
            )


class TestAESField(unittest.TestCase):
    def test_aes_modulus(self):
        F = aes_field()

        self.assertEqual(F.order(), 256)
        self.assertEqual(F.degree(), 8)
        self.assertTrue(F.modulus().is_irreducible())

    def test_byte_representation(self):
        F = aes_field()

        for i in range(256):
            self.assertEqual(
                to_byte(from_byte(F, i)),
                i,
            )

    def test_known_aes_vector(self):
        F = aes_field()

        a = from_byte(F, 0x57)
        b = from_byte(F, 0x83)

        self.assertEqual(to_byte(a * b), 0xC1)
        self.assertEqual(gf_multiply(0x57, 0x83), 0xC1)

    def test_exhaustive_aes_arithmetic(self):
        F = aes_field()

        elements = [from_byte(F, i) for i in range(256)]

        for i, j in product(range(256), repeat=2):
            self.assertEqual(
                to_byte(elements[i] + elements[j]),
                i ^ j,
            )

            self.assertEqual(
                to_byte(elements[i] * elements[j]),
                gf_multiply(i, j),
            )


if __name__ == "__main__":
    unittest.main(verbosity=2)
