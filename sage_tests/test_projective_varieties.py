"""Projective spaces, homogeneous polynomials and ideals."""

import unittest
from itertools import product

from sage.all import GF, QQ, PolynomialRing, ProjectiveSpace


def normalize_projective_coordinates(coordinates):
    """Normalize using the first nonzero coordinate."""
    for coordinate in coordinates:
        if coordinate != 0:
            return tuple(value / coordinate for value in coordinates)

    raise ValueError("The zero vector is not a projective point")


class TestProjectiveSpace(unittest.TestCase):
    """Projective coordinates and finite projective spaces."""

    def setUp(self):
        self.P = ProjectiveSpace(
            QQ,
            2,
            names=("x", "y", "z"),
        )

    def test_projective_space_construction(self):
        P = self.P
        R = P.coordinate_ring()

        self.assertEqual(P.dimension(), 2)
        self.assertEqual(P.base_ring(), QQ)
        self.assertEqual(R.base_ring(), QQ)
        self.assertEqual(R.ngens(), 3)

    def test_projective_point_equivalence(self):
        P = self.P

        a = P([1, 2, 3])
        b = P([2, 4, 6])
        c = P([-1, -2, -3])
        d = P([1, 2, 4])

        self.assertEqual(a, b)
        self.assertEqual(a, c)
        self.assertNotEqual(a, d)

    def test_projective_scaling(self):
        P = self.P
        point = P([1, 2, 3])

        checks = 0

        for n in range(-20, 21):
            if n == 0:
                continue

            scalar = QQ(n) / 7

            scaled = P(
                [
                    scalar,
                    2 * scalar,
                    3 * scalar,
                ]
            )

            self.assertEqual(point, scaled)
            checks += 1

        self.assertEqual(checks, 40)

    def test_zero_vector_rejection(self):
        with self.assertRaises((ValueError, TypeError)):
            self.P([0, 0, 0])

        with self.assertRaises(ValueError):
            normalize_projective_coordinates((QQ(0), QQ(0), QQ(0)))

    def test_standard_projective_points(self):
        P = self.P

        points = [
            P([1, 0, 0]),
            P([0, 1, 0]),
            P([0, 0, 1]),
        ]

        for i in range(3):
            for j in range(3):
                self.assertEqual(
                    points[i] == points[j],
                    i == j,
                )

    def test_finite_projective_space_cardinality(self):
        for p in [2, 3, 5, 7, 17]:
            for n in [1, 2, 3]:
                with self.subTest(p=p, dimension=n):
                    P = ProjectiveSpace(GF(p), n)

                    expected = (p ** (n + 1) - 1) // (p - 1)

                    self.assertEqual(
                        len(list(P)),
                        expected,
                    )

    def test_independent_projective_normalization(self):
        for p in [2, 3, 5, 7, 17]:
            with self.subTest(characteristic=p):
                K = GF(p)

                normalized = {
                    normalize_projective_coordinates(v)
                    for v in product(K, repeat=3)
                    if any(v)
                }

                P = ProjectiveSpace(K, 2)

                sage_points = {
                    normalize_projective_coordinates(tuple(point)) for point in P
                }

                self.assertEqual(
                    len(normalized),
                    p**2 + p + 1,
                )

                self.assertEqual(
                    normalized,
                    sage_points,
                )


class TestHomogeneousPolynomials(unittest.TestCase):
    """Graded polynomial arithmetic and Euler identities."""

    def setUp(self):
        self.R = PolynomialRing(
            QQ,
            names=("x", "y", "z"),
            order="degrevlex",
        )

    def test_homogeneity_detection(self):
        x, y, z = self.R.gens()

        f = x**3 + 2 * x * y * z - 5 * z**3
        g = x**2 + y + 1

        self.assertTrue(f.is_homogeneous())
        self.assertEqual(f.total_degree(), 3)
        self.assertFalse(g.is_homogeneous())

    def test_homogeneous_scaling_law(self):
        x, y, z = self.R.gens()

        f = x**3 + 2 * x * y * z - 5 * z**3

        checks = 0

        for a, b, c in product(
            range(-3, 4),
            repeat=3,
        ):
            for scalar in [-3, -1, 1, 2, 5]:
                self.assertEqual(
                    f(scalar * a, scalar * b, scalar * c),
                    scalar**3 * f(a, b, c),
                )

                checks += 1

        self.assertEqual(checks, 1715)

    def test_homogeneous_components(self):
        R = self.R
        x, y, z = R.gens()

        f = x**3 + x * y**2 + 2 * x * y + 5 * z + 7

        components = {}

        for exponent, coefficient in f.dict().items():
            degree = sum(exponent)

            monomial = R(coefficient)

            for variable, power in zip(
                R.gens(),
                exponent,
                strict=True,
            ):
                monomial *= variable**power

            components[degree] = components.get(degree, R(0)) + monomial

        expected = {
            3: x**3 + x * y**2,
            2: 2 * x * y,
            1: 5 * z,
            0: R(7),
        }

        self.assertEqual(components, expected)

        self.assertEqual(
            sum(components.values(), R(0)),
            f,
        )

        for degree, component in components.items():
            self.assertTrue(component.is_homogeneous())

            self.assertEqual(
                component.total_degree(),
                degree,
            )

    def test_graded_multiplication(self):
        x, y, z = self.R.gens()

        f = x**3 + 2 * x * y * z - 5 * z**3
        g = x**2 + y * z

        h = f * g

        self.assertTrue(h.is_homogeneous())
        self.assertEqual(h.total_degree(), 5)

    def test_homogeneous_derivatives(self):
        x, y, z = self.R.gens()

        f = x**3 + 2 * x * y * z - 5 * z**3

        expected = [
            3 * x**2 + 2 * y * z,
            2 * x * z,
            2 * x * y - 15 * z**2,
        ]

        for variable, derivative in zip(
            self.R.gens(),
            expected,
            strict=True,
        ):
            actual = f.derivative(variable)

            self.assertEqual(actual, derivative)
            self.assertTrue(actual.is_homogeneous())
            self.assertEqual(actual.total_degree(), 2)

    def test_euler_identity(self):
        R = self.R
        x, y, z = R.gens()

        f = x**3 + 2 * x * y * z - 5 * z**3

        lhs = sum(
            (variable * f.derivative(variable) for variable in R.gens()),
            R(0),
        )

        self.assertEqual(lhs, 3 * f)

    def test_positive_characteristic_homogeneity(self):
        for p in [2, 3, 5, 17]:
            with self.subTest(characteristic=p):
                R = PolynomialRing(
                    GF(p),
                    names=("u", "v", "w"),
                )

                u, v, w = R.gens()

                f = u**p + v**p + w**p

                self.assertTrue(f.is_homogeneous())
                self.assertEqual(f.total_degree(), p)

                for variable in R.gens():
                    self.assertEqual(
                        f.derivative(variable),
                        0,
                    )

                self.assertEqual(
                    f,
                    (u + v + w) ** p,
                )


class TestHomogeneousIdeals(unittest.TestCase):
    """Homogeneous ideals and projective saturation."""

    def setUp(self):
        self.R = PolynomialRing(
            QQ,
            names=("x", "y", "z"),
            order="degrevlex",
        )

    def verify_homogeneous_basis(self, I):
        for g in I.groebner_basis():
            self.assertTrue(g.is_homogeneous())

    def test_homogeneous_ideal(self):
        R = self.R
        x, y, z = R.gens()

        I = R.ideal(
            [
                x**2 - y * z,
                y**2 - x * z,
            ]
        )

        for g in I.gens():
            self.assertTrue(g.is_homogeneous())

        self.verify_homogeneous_basis(I)

    def test_nonhomogeneous_ideal(self):
        R = self.R
        x, _, _ = R.gens()

        I = R.ideal(x - 1)

        self.assertFalse((x - 1).is_homogeneous())
        self.assertIn(x - 1, I)
        self.assertNotIn(x, I)
        self.assertNotIn(R(1), I)

    def test_homogeneous_component_membership(self):
        R = self.R
        x, y, z = R.gens()

        I = R.ideal([x**2, y * z])

        f = x**3 + x**2 + y * z

        self.assertIn(f, I)
        self.assertIn(x**3, I)
        self.assertIn(x**2 + y * z, I)

    def test_homogeneous_ideal_sum(self):
        R = self.R
        x, y, z = R.gens()

        I = R.ideal(x**2)
        J = R.ideal(y * z)

        S = I + J

        self.assertEqual(
            S,
            R.ideal([x**2, y * z]),
        )

        self.verify_homogeneous_basis(S)

    def test_homogeneous_ideal_product(self):
        R = self.R
        x, y, z = R.gens()

        I = R.ideal(x**2)
        J = R.ideal(y * z)

        P = I * J

        self.assertEqual(
            P,
            R.ideal(x**2 * y * z),
        )

        self.verify_homogeneous_basis(P)

    def test_homogeneous_ideal_intersection(self):
        R = self.R
        x, y, z = R.gens()

        I = R.ideal(x**2)
        J = R.ideal(y * z)

        K = I.intersection(J)

        self.assertEqual(
            K,
            R.ideal(x**2 * y * z),
        )

        self.verify_homogeneous_basis(K)

    def test_homogeneous_radical(self):
        R = self.R
        x, y, _ = R.gens()

        I = R.ideal([x**2, y**3])

        J = I.radical()

        self.assertEqual(
            J,
            R.ideal([x, y]),
        )

        self.verify_homogeneous_basis(J)

    def test_irrelevant_ideal(self):
        R = self.R
        x, y, z = R.gens()

        M = R.ideal([x, y, z])

        self.assertTrue(M.is_prime())
        self.assertEqual(M.dimension(), 0)

        self.assertEqual(
            M**2,
            R.ideal(
                [
                    x**2,
                    x * y,
                    x * z,
                    y**2,
                    y * z,
                    z**2,
                ]
            ),
        )

    def test_projective_saturation(self):
        R = self.R
        x, y, z = R.gens()

        M = R.ideal([x, y, z])
        I = R.ideal(x * z)

        J = I * M

        S, exponent = J.saturation(M)

        self.assertNotEqual(J, I)
        self.assertEqual(S, I)
        self.assertEqual(exponent, 1)

        self.assertEqual(
            J.quotient(M),
            I,
        )

        self.assertEqual(
            S.quotient(M),
            S,
        )

        self.verify_homogeneous_basis(S)

    def test_finite_field_homogeneous_ideals(self):
        for p in [2, 3, 5, 17]:
            with self.subTest(characteristic=p):
                R = PolynomialRing(
                    GF(p),
                    names=("u", "v", "w"),
                    order="degrevlex",
                )

                u, v, w = R.gens()

                I = R.ideal(
                    [
                        u**2 - v * w,
                        v**2 - u * w,
                    ]
                )

                self.verify_homogeneous_basis(I)


if __name__ == "__main__":
    unittest.main()
