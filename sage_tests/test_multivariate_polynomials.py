"""Exact multivariate polynomial tests over rational and finite fields."""

import unittest

from sage.all import GF, QQ, ZZ, PolynomialRing, QuadraticField


class TestMultivariatePolynomials(unittest.TestCase):
    """Verify polynomial arithmetic and algebraic structures."""

    def setUp(self):
        self.R = PolynomialRing(
            QQ,
            names=("x", "y", "z"),
            order="degrevlex",
        )
        self.x, self.y, self.z = self.R.gens()

    def test_ring_construction(self):
        for K in [ZZ, QQ, GF(17), GF(256, "a")]:
            with self.subTest(base_ring=K):
                R = PolynomialRing(
                    K,
                    names=("x", "y", "z"),
                    order="degrevlex",
                )

                self.assertEqual(R.base_ring(), K)
                self.assertEqual(R.ngens(), 3)
                self.assertTrue(R.is_integral_domain())
                self.assertEqual(
                    R.characteristic(),
                    K.characteristic(),
                )

    def test_polynomial_degrees(self):
        x, y, z = self.R.gens()

        f = 3 * x**2 * y + 5 * y * z**3 - 7 * x * z + 11

        self.assertEqual(f.total_degree(), 4)
        self.assertEqual(f.degree(x), 2)
        self.assertEqual(f.degree(y), 1)
        self.assertEqual(f.degree(z), 3)

    def test_polynomial_coefficients(self):
        x, y, z = self.R.gens()

        f = 3 * x**2 * y + 5 * y * z**3 - 7 * x * z + 11

        actual = {
            tuple(exponent): coefficient for exponent, coefficient in f.dict().items()
        }

        expected = {
            (2, 1, 0): 3,
            (0, 1, 3): 5,
            (1, 0, 1): -7,
            (0, 0, 0): 11,
        }

        self.assertEqual(actual, expected)
        self.assertEqual(f.monomial_coefficient(x**2 * y), 3)
        self.assertEqual(f.monomial_coefficient(z**2), 0)

    def test_polynomial_arithmetic(self):
        x, y, z = self.R.gens()

        f = x**2 + y * z
        g = x * y + z**2
        h = x - y + z

        self.assertEqual(f + g, g + f)
        self.assertEqual(f * g, g * f)
        self.assertEqual(f * (g + h), f * g + f * h)
        self.assertEqual((f + g) + h, f + (g + h))
        self.assertEqual((f * g) * h, f * (g * h))
        self.assertEqual(f - f, self.R(0))
        self.assertEqual(f * self.R(1), f)

    def test_monomial_ordering(self):
        for order in ["lex", "deglex", "degrevlex"]:
            with self.subTest(order=order):
                R = PolynomialRing(
                    QQ,
                    names=("x", "y", "z"),
                    order=order,
                )

                x, y, z = R.gens()
                f = x**3 + x * y**3 + y**2 * z**2

                expected = x**3 if order == "lex" else x * y**3

                self.assertEqual(f.lm(), expected)
                self.assertEqual(f.lc(), 1)
                self.assertEqual(f.lt(), expected)

    def test_partial_derivatives(self):
        x, y, z = self.R.gens()

        f = 3 * x**2 * y + 5 * y * z**3 - 7 * x * z + 11

        self.assertEqual(f.derivative(x), 6 * x * y - 7 * z)
        self.assertEqual(f.derivative(y), 3 * x**2 + 5 * z**3)
        self.assertEqual(f.derivative(z), 15 * y * z**2 - 7 * x)

    def test_gradient_and_hessian(self):
        x, y, z = self.R.gens()

        f = 3 * x**2 * y + 5 * y * z**3 - 7 * x * z + 11

        variables = self.R.gens()

        gradient = [f.derivative(v) for v in variables]

        self.assertEqual(
            gradient,
            [
                6 * x * y - 7 * z,
                3 * x**2 + 5 * z**3,
                15 * y * z**2 - 7 * x,
            ],
        )

        hessian = [
            [f.derivative(a).derivative(b) for b in variables] for a in variables
        ]

        expected = [
            [6 * y, 6 * x, -7],
            [6 * x, 0, 15 * z**2],
            [-7, 15 * z**2, 30 * y * z],
        ]

        self.assertEqual(hessian, expected)

        for i in range(3):
            for j in range(3):
                self.assertEqual(
                    hessian[i][j],
                    hessian[j][i],
                )

    def test_product_rule(self):
        x, y, z = self.R.gens()

        f = x**2 + y * z
        g = x * y + z**2

        for v in self.R.gens():
            with self.subTest(variable=v):
                self.assertEqual(
                    (f * g).derivative(v),
                    f.derivative(v) * g + f * g.derivative(v),
                )

    def test_exact_evaluation(self):
        x, y, z = self.R.gens()

        f = 3 * x**2 * y + 5 * y * z**3 - 7 * x * z + 11

        self.assertEqual(f(1, 2, 3), 266)
        self.assertEqual(f(0, 0, 0), 11)

        g = x * y + z - x**2 - QQ(1) / 12

        self.assertEqual(
            g(QQ(1) / 2, QQ(2) / 3, QQ(3) / 4),
            QQ(3) / 4,
        )

    def test_polynomial_substitution(self):
        x, y, z = self.R.gens()

        f = 3 * x**2 * y + 5 * y * z**3 - 7 * x * z + 11

        expected = 3 * y**3 + 6 * y**2 + 3 * y + 5 * y * z**3 - 7 * y * z - 7 * z + 11

        self.assertEqual(
            f.subs({x: y + 1}),
            expected,
        )

    def test_ring_homomorphism(self):
        x, y, z = self.R.gens()

        phi = self.R.hom([y + 1, y, z], self.R)

        f = x**2 + y * z
        g = x * y + z**2

        self.assertEqual(phi(x), y + 1)
        self.assertEqual(phi(f + g), phi(f) + phi(g))
        self.assertEqual(phi(f * g), phi(f) * phi(g))
        self.assertEqual(phi(self.R(1)), self.R(1))

    def test_evaluation_homomorphism(self):
        x, y, z = self.R.gens()

        f = 3 * x**2 * y + 5 * y * z**3 - 7 * x * z + 11

        ev = self.R.hom(
            [QQ(1), QQ(2), QQ(3)],
            QQ,
        )

        self.assertEqual(ev(f), 266)

    def test_rational_factorization(self):
        x, y, _ = self.R.gens()

        f = x**2 - y**2
        factors = f.factor()

        self.assertEqual(factors.prod(), f)
        self.assertEqual(len(factors), 2)

    def test_repeated_factors(self):
        x, y, _ = self.R.gens()

        f = (x + y) ** 3 * (x - y) ** 2
        factors = f.factor()

        self.assertEqual(factors.prod(), f)
        self.assertEqual(
            sorted(m for _, m in factors),
            [2, 3],
        )

    def test_irreducibility_over_rationals(self):
        x, y, _ = self.R.gens()

        f = x**2 + y**2
        factors = f.factor()

        self.assertEqual(factors.prod(), f)
        self.assertEqual(len(factors), 1)

        factor, multiplicity = next(iter(factors))

        self.assertEqual(multiplicity, 1)
        self.assertEqual(factor.total_degree(), 2)

    def test_factorization_over_quadratic_field(self):
        K = QuadraticField(-1, "i")

        R = PolynomialRing(K, names=("x", "y"))
        x, y = R.gens()

        f = x**2 + y**2
        factors = f.factor()

        self.assertEqual(factors.prod(), f)
        self.assertEqual(len(factors), 2)

        self.assertTrue(all(factor.total_degree() == 1 for factor, _ in factors))

    def test_factorization_characteristic_two(self):
        R = PolynomialRing(GF(2), names=("x", "y"))
        x, y = R.gens()

        f = x**2 + y**2
        factors = f.factor()

        self.assertEqual(f, (x + y) ** 2)
        self.assertEqual(factors.prod(), f)
        self.assertEqual(len(factors), 1)
        self.assertEqual(next(iter(factors))[1], 2)

    def test_factorization_over_gf17(self):
        R = PolynomialRing(GF(17), names=("x", "y"))
        x, y = R.gens()

        f = x**2 + y**2

        self.assertEqual(f, (x - 4 * y) * (x + 4 * y))
        self.assertEqual(f.factor().prod(), f)
        self.assertEqual(len(f.factor()), 2)

    def test_polynomial_gcd(self):
        x, y, _ = self.R.gens()

        f = (x + y) ** 2 * (x - y)
        g = (x + y) * (x - y) ** 2

        d = f.gcd(g)

        self.assertEqual(d, x**2 - y**2)
        self.assertTrue(d.divides(f))
        self.assertTrue(d.divides(g))

    def test_polynomial_lcm(self):
        x, y, _ = self.R.gens()

        f = (x + y) ** 2 * (x - y)
        g = (x + y) * (x - y) ** 2

        m = f.lcm(g)

        self.assertEqual(m, (x**2 - y**2) ** 2)
        self.assertTrue(f.divides(m))
        self.assertTrue(g.divides(m))
        self.assertEqual(f.gcd(g) * m, f * g)

    def test_coprime_polynomials(self):
        x, y, _ = self.R.gens()

        self.assertEqual((x + y).gcd(x - y), 1)

    def test_gcd_with_zero(self):
        x, y, _ = self.R.gens()

        f = x**2 - y**2

        self.assertEqual(f.gcd(self.R(0)), f)

    def test_finite_field_gcd(self):
        R = PolynomialRing(GF(17), names=("u", "v"))
        u, v = R.gens()

        f = (u + v) ** 3 * (u - v)
        g = (u + v) ** 2 * (u - v) ** 4

        self.assertEqual(
            f.gcd(g),
            (u + v) ** 2 * (u - v),
        )

    def test_prime_field_polynomials(self):
        for p in [2, 3, 5, 17, 101]:
            with self.subTest(characteristic=p):
                K = GF(p)

                R = PolynomialRing(
                    K,
                    names=("x", "y", "z"),
                )

                x, y, z = R.gens()

                self.assertEqual(R.characteristic(), p)
                self.assertEqual(p * x, 0)

                self.assertEqual(
                    (x + y + z) ** p,
                    x**p + y**p + z**p,
                )

                f = x**p + y**p + z**p

                self.assertNotEqual(f, 0)

                for v in R.gens():
                    self.assertEqual(f.derivative(v), 0)

                g = x**2 + 3 * x * y + y**2 + z

                self.assertEqual(g(2, 3, 4), K(35))

    def test_extension_field_polynomials(self):
        for p, n in [(2, 8), (3, 4), (5, 4), (7, 2)]:
            with self.subTest(characteristic=p, degree=n):
                K = GF(p**n, "a")
                a = K.gen()

                R = PolynomialRing(
                    K,
                    names=("x", "y", "z"),
                )

                x, y, z = R.gens()

                self.assertEqual(K.characteristic(), p)
                self.assertEqual(K.degree(), n)
                self.assertEqual(K.cardinality(), p**n)
                self.assertTrue(K.modulus().is_irreducible())
                self.assertEqual(K.modulus()(a), 0)

                f = a * x**2 + (a + 1) * y * z + a**2

                self.assertEqual(
                    f.monomial_coefficient(x**2),
                    a,
                )

                self.assertEqual(
                    f.monomial_coefficient(y * z),
                    a + 1,
                )

                self.assertEqual(
                    (a * x + y) ** p,
                    a**p * x**p + y**p,
                )

                self.assertEqual(a ** (p**n), a)
                self.assertEqual(f(a, 1, 0), a**3 + a**2)

                h = (x + a * y) * (x - z)

                self.assertEqual(h.factor().prod(), h)
                self.assertEqual(len(h.factor()), 2)


if __name__ == "__main__":
    unittest.main()
