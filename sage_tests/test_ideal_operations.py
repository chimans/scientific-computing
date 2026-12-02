"""Exact ideal operations in multivariate polynomial rings."""

import unittest

from sage.all import GF, QQ, PolynomialRing


def is_maximal_polynomial_ideal(ideal):
    """Test maximality in a polynomial ring over a field."""
    ring = ideal.ring()

    if not ring.base_ring().is_field():
        raise ValueError("The base ring must be a field")

    return ring(1) not in ideal and ideal.is_prime() and ideal.dimension() == 0


class TestIdealOperations(unittest.TestCase):
    """Verify computational ideal theory using SageMath."""

    def setUp(self):
        self.R = PolynomialRing(
            QQ,
            names=("x", "y"),
            order="degrevlex",
        )

        self.x, self.y = self.R.gens()

    # 01. Ideal construction

    def test_principal_ideal(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal(x**2 - y)

        self.assertIn(x**2 - y, I)
        self.assertNotIn(x, I)
        self.assertNotIn(R(1), I)

    def test_multiple_generators(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2, y])

        self.assertIn(x**2, I)
        self.assertIn(y, I)
        self.assertIn(x**2 + y, I)
        self.assertNotIn(x, I)

    def test_zero_and_unit_ideals(self):
        R = self.R
        x, y = R.gens()

        Z = R.ideal(0)
        U = R.ideal(1)

        self.assertTrue(Z.is_zero())
        self.assertIn(R(0), Z)
        self.assertNotIn(R(1), Z)
        self.assertNotIn(x, Z)

        self.assertIn(R(1), U)
        self.assertIn(x, U)
        self.assertIn(y, U)

    # 02. Membership and reduction

    def test_ideal_membership(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2, y])

        members = [
            x**2,
            x**3,
            x * y,
            y**2,
            x**2 + y,
            x**5 + x * y**3,
        ]

        nonmembers = [
            R(1),
            x,
            x + 1,
            x + y,
        ]

        for f in members:
            with self.subTest(polynomial=f):
                self.assertIn(f, I)

        for f in nonmembers:
            with self.subTest(polynomial=f):
                self.assertNotIn(f, I)

    def test_ideal_closure(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2, y])

        f = x**2 + y
        g = x * y + y**2
        h = x + y + 1

        self.assertIn(f, I)
        self.assertIn(g, I)
        self.assertIn(f + g, I)
        self.assertIn(f - g, I)
        self.assertIn(h * f, I)

    def test_ideal_normal_form(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2, y])

        self.assertEqual(
            list(I.groebner_basis()),
            [x**2, y],
        )

        self.assertEqual(I.reduce(x**3 + y**2), 0)
        self.assertEqual(I.reduce(x + y), x)
        self.assertEqual(I.reduce(R(1)), 1)

    # 03. Equality and inclusion

    def test_ideal_equality(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x, y])
        J = R.ideal([x + y, x - y])
        K = R.ideal([x, y, x * y, x**2])

        self.assertEqual(I, J)
        self.assertEqual(I, K)

    def test_strict_ideal_inclusion(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2, y**2])
        J = R.ideal([x, y])

        self.assertTrue(all(g in J for g in I.gens()))

        self.assertNotEqual(I, J)
        self.assertNotIn(x, I)
        self.assertIn(x, J)

    def test_equality_characteristic_two(self):
        R = PolynomialRing(
            GF(2),
            names=("u", "v"),
        )

        u, v = R.gens()

        I = R.ideal([u + v, u - v])
        J = R.ideal(u + v)
        M = R.ideal([u, v])

        self.assertEqual(I, J)
        self.assertNotEqual(I, M)

    # 04. Ideal sum

    def test_ideal_sum(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2, y])
        J = R.ideal([x, y**2])
        K = R.ideal(x + y)

        Z = R.ideal(0)
        U = R.ideal(1)

        self.assertEqual(
            I + J,
            R.ideal([x, y]),
        )

        self.assertEqual(I + J, J + I)
        self.assertEqual((I + J) + K, I + (J + K))
        self.assertEqual(I + Z, I)
        self.assertEqual(I + U, U)

    def test_comaximal_ideal_sum(self):
        R = self.R
        x, _ = R.gens()

        I = R.ideal(x)
        J = R.ideal(x - 1)

        self.assertEqual(I + J, R.ideal(1))

    # 05. Ideal product

    def test_ideal_product(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x, y])
        J = R.ideal([x**2, y**2])

        expected = R.ideal(
            [
                x**3,
                x**2 * y,
                x * y**2,
                y**3,
            ]
        )

        P = I * J

        self.assertEqual(P, expected)
        self.assertEqual(I * J, J * I)
        self.assertIn(x**3, P)
        self.assertIn(x**2 * y, P)
        self.assertNotIn(x**2, P)

    def test_product_distributivity(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x, y])
        J = R.ideal(x**2)
        K = R.ideal(y**2)

        Z = R.ideal(0)
        U = R.ideal(1)

        self.assertEqual(
            I * (J + K),
            I * J + I * K,
        )

        self.assertEqual(I * U, I)
        self.assertEqual(I * Z, Z)
        self.assertEqual((I * J) * K, I * (J * K))

    # 06. Ideal intersection

    def test_ideal_intersection(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2, y])
        J = R.ideal([x, y**2])

        K = I.intersection(J)

        self.assertEqual(
            K,
            R.ideal([x**2, x * y, y**2]),
        )

        self.assertEqual(K, J.intersection(I))

        for g in K.gens():
            self.assertIn(g, I)
            self.assertIn(g, J)

        self.assertNotIn(x, K)
        self.assertNotIn(y, K)

    def test_intersection_vs_product(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2, y])
        J = R.ideal([x, y**2])

        K = I.intersection(J)
        P = I * J

        self.assertEqual(
            P,
            R.ideal([x**3, x * y, y**3]),
        )

        self.assertTrue(all(g in K for g in P.gens()))

        self.assertNotEqual(K, P)
        self.assertIn(x**2, K)
        self.assertNotIn(x**2, P)

    def test_special_intersections(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal(x)
        J = R.ideal(x - 1)

        self.assertEqual(
            I.intersection(J),
            I * J,
        )

        self.assertEqual(
            R.ideal(x).intersection(R.ideal(y)),
            R.ideal(x * y),
        )

    # 07. Ideal powers

    def test_ideal_power_generators(self):
        R = self.R
        x, y = R.gens()

        M = R.ideal([x, y])

        for n in range(7):
            with self.subTest(power=n):
                expected = R.ideal([x**a * y ** (n - a) for a in range(n + 1)])

                self.assertEqual(M**n, expected)

    def test_ideal_power_identities(self):
        R = self.R
        x, y = R.gens()

        M = R.ideal([x, y])

        self.assertEqual(M**0, R.ideal(1))
        self.assertEqual(M**1, M)

        for a in range(4):
            for b in range(4):
                self.assertEqual(
                    M**a * M**b,
                    M ** (a + b),
                )

        for n in range(6):
            current = M**n
            following = M ** (n + 1)

            self.assertTrue(all(g in current for g in following.gens()))

            self.assertNotEqual(current, following)

    def test_monomial_membership_in_powers(self):
        R = self.R
        x, y = R.gens()

        M = R.ideal([x, y])

        checks = 0

        for n in range(1, 7):
            I = M**n

            for a in range(7):
                for b in range(7):
                    self.assertEqual(
                        x**a * y**b in I,
                        a + b >= n,
                    )

                    checks += 1

        self.assertEqual(checks, 294)

    # 08. Ideal quotient

    def test_ideal_quotient(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2, x * y])
        J = R.ideal(x)

        Q = I.quotient(J)

        self.assertEqual(
            Q,
            R.ideal([x, y]),
        )

        self.assertIn(x, Q)
        self.assertIn(y, Q)
        self.assertNotIn(R(1), Q)

        for g in Q.gens():
            for h in J.gens():
                self.assertIn(g * h, I)

    def test_monomial_ideal_quotient(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal(x**3 * y**2)
        J = R.ideal(x * y)

        self.assertEqual(
            I.quotient(J),
            R.ideal(x**2 * y),
        )

    def test_ideal_quotient_identities(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2, x * y])
        U = R.ideal(1)

        self.assertEqual(I.quotient(U), I)
        self.assertEqual(I.quotient(I), U)

    # 09. Radical ideals

    def test_radical_ideal(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2, y**3])
        M = R.ideal([x, y])

        radical = I.radical()

        self.assertEqual(radical, M)
        self.assertNotEqual(I, radical)
        self.assertEqual(radical.radical(), radical)

        for n in range(1, 6):
            self.assertEqual(
                (M**n).radical(),
                M,
            )

    def test_radical_of_principal_ideal(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal(x**3 * y**2)

        self.assertEqual(
            I.radical(),
            R.ideal(x * y),
        )

    def test_radical_characteristic_two(self):
        R = PolynomialRing(
            GF(2),
            names=("u", "v"),
        )

        u, v = R.gens()

        I = R.ideal(u**2 + v**2)
        J = R.ideal(u + v)

        self.assertEqual(I.radical(), J)
        self.assertNotEqual(I, J)

    # 10. Prime and maximal ideals

    def test_prime_ideals(self):
        R = self.R
        x, y = R.gens()

        cases = [
            (R.ideal(0), True, 2),
            (R.ideal(x), True, 1),
            (R.ideal([x, y]), True, 0),
            (R.ideal(x * y), False, 1),
            (R.ideal([x**2, y]), False, 0),
        ]

        for I, prime, dimension in cases:
            with self.subTest(ideal=I):
                self.assertEqual(I.is_prime(), prime)
                self.assertEqual(I.dimension(), dimension)

        I = R.ideal(x * y)

        self.assertEqual(I.radical(), I)
        self.assertNotIn(x, I)
        self.assertNotIn(y, I)
        self.assertIn(x * y, I)

    def test_maximal_ideals_over_rationals(self):
        R = self.R
        x, y = R.gens()

        cases = [
            (R.ideal(0), False),
            (R.ideal(x), False),
            (R.ideal([x, y]), True),
            (R.ideal([x**2, y]), False),
            (R.ideal([x**2 + 1, y]), True),
            (R.ideal(1), False),
        ]

        for I, expected in cases:
            with self.subTest(ideal=I):
                self.assertEqual(
                    is_maximal_polynomial_ideal(I),
                    expected,
                )

    def test_maximal_ideal_over_finite_field(self):
        R = PolynomialRing(
            GF(17),
            names=("u", "v"),
        )

        u, v = R.gens()

        I = R.ideal([u - 3, v - 5])

        self.assertTrue(I.is_prime())
        self.assertEqual(I.dimension(), 0)

        self.assertTrue(is_maximal_polynomial_ideal(I))

    # 11. Saturation

    def test_ideal_saturation(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal(x**3 * y**2)
        J = R.ideal(x)

        S, exponent = I.saturation(J)

        self.assertEqual(S, R.ideal(y**2))
        self.assertEqual(exponent, 3)

        for n in range(5):
            expected = R.ideal(x ** max(3 - n, 0) * y**2)

            self.assertEqual(
                I.quotient(J**n),
                expected,
            )

        self.assertEqual(S.quotient(J), S)
        self.assertEqual(I.quotient(J**3), S)

    def test_saturation_identities(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal(x * y)

        Sx, _ = I.saturation(R.ideal(x))
        Sy, _ = I.saturation(R.ideal(y))

        self.assertEqual(Sx, R.ideal(y))
        self.assertEqual(Sy, R.ideal(x))

        Sxx, _ = Sx.saturation(R.ideal(x))
        Syy, _ = Sy.saturation(R.ideal(y))

        self.assertEqual(Sxx, Sx)
        self.assertEqual(Syy, Sy)


if __name__ == "__main__":
    unittest.main()
