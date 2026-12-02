"""Exact computational tests for affine algebraic geometry."""

import unittest
from itertools import product

from sage.all import GF, QQ, AffineSpace, PolynomialRing, QQbar


def vanishing_ideal(R, points):
    """Construct the vanishing ideal of a finite set of points."""
    I = R.ideal(1)

    for point in points:
        J = R.ideal([x - a for x, a in zip(R.gens(), point, strict=True)])

        I = I.intersection(J)

    return I


def zero_set(K, polynomials):
    """Enumerate the common zeros in a finite affine plane."""
    return {
        (a, b)
        for a, b in product(K, repeat=2)
        if all(f(a, b) == 0 for f in polynomials)
    }


class TestAffineVarieties(unittest.TestCase):
    """Affine varieties, ideals, points and polynomial maps."""

    def setUp(self):
        self.A = AffineSpace(
            QQ,
            2,
            names=("x", "y"),
        )

        self.R = self.A.coordinate_ring()
        self.x, self.y = self.R.gens()

    # 01. Affine space and algebraic sets

    def test_affine_space(self):
        self.assertEqual(self.A.dimension(), 2)
        self.assertEqual(self.R.base_ring(), QQ)
        self.assertEqual(self.R.ngens(), 2)

    def test_affine_line(self):
        y = self.y

        X = self.A.subscheme([y])

        self.assertEqual(X.dimension(), 1)

        for a in range(-10, 11):
            self.assertEqual(y(a, 0), 0)

    def test_affine_circle(self):
        x, y = self.R.gens()

        f = x**2 + y**2 - 1
        X = self.A.subscheme([f])

        self.assertEqual(X.dimension(), 1)

        points = [
            (1, 0),
            (-1, 0),
            (0, 1),
            (0, -1),
            (QQ(3) / 5, QQ(4) / 5),
        ]

        for a, b in points:
            self.assertEqual(f(a, b), 0)

    def test_affine_parabola(self):
        x, y = self.R.gens()

        f = y - x**2
        X = self.A.subscheme([f])

        self.assertEqual(X.dimension(), 1)

        for a in range(-10, 11):
            self.assertEqual(f(a, a**2), 0)

    # 02. Vanishing ideals

    def test_single_point_vanishing_ideal(self):
        R = self.R
        x, y = R.gens()

        I = vanishing_ideal(R, [(2, 3)])

        self.assertEqual(
            I,
            R.ideal([x - 2, y - 3]),
        )

        self.assertEqual(I.dimension(), 0)
        self.assertTrue(I.is_prime())

    def test_two_point_vanishing_ideal(self):
        R = self.R
        x, y = R.gens()

        I = vanishing_ideal(
            R,
            [(1, 0), (-1, 0)],
        )

        self.assertEqual(
            I,
            R.ideal([x**2 - 1, y]),
        )

        self.assertEqual(I.radical(), I)
        self.assertFalse(I.is_prime())

    def test_finite_point_reconstruction(self):
        R = self.R
        x, y = R.gens()

        points = [
            (0, 0),
            (1, 2),
            (2, 4),
            (3, 6),
        ]

        I = vanishing_ideal(R, points)

        J = R.ideal(
            [
                y - 2 * x,
                x * (x - 1) * (x - 2) * (x - 3),
            ]
        )

        self.assertEqual(I, J)
        self.assertEqual(I.dimension(), 0)

        actual = {(point[x], point[y]) for point in I.variety(ring=QQ)}

        self.assertEqual(actual, set(points))

    def test_empty_and_finite_field_vanishing_ideals(self):
        R = self.R

        self.assertEqual(
            vanishing_ideal(R, []),
            R.ideal(1),
        )

        K = GF(5)

        S = PolynomialRing(
            K,
            names=("u", "v"),
        )

        u, v = S.gens()

        I = vanishing_ideal(
            S,
            list(product(K, repeat=2)),
        )

        self.assertEqual(
            I,
            S.ideal([u**5 - u, v**5 - v]),
        )

    # 03. Union and intersection

    def test_coordinate_axes(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal(x)
        J = R.ideal(y)

        self.assertEqual(
            I + J,
            R.ideal([x, y]),
        )

        self.assertEqual(
            I.intersection(J),
            R.ideal(x * y),
        )

    def test_disjoint_affine_lines(self):
        R = self.R
        x, _ = R.gens()

        I = R.ideal(x)
        J = R.ideal(x - 1)

        self.assertEqual(I + J, R.ideal(1))

        self.assertEqual(
            I.intersection(J),
            R.ideal(x * (x - 1)),
        )

    def test_finite_field_set_operations(self):
        for p in [2, 3, 5, 7, 17, 101]:
            with self.subTest(characteristic=p):
                K = GF(p)

                R = PolynomialRing(
                    K,
                    names=("u", "v"),
                )

                u, v = R.gens()

                I = R.ideal(u * v)
                J = R.ideal(u**2 + v**2 - 1)

                X = zero_set(K, I.gens())
                Y = zero_set(K, J.gens())

                self.assertEqual(
                    zero_set(K, (I + J).gens()),
                    X & Y,
                )

                self.assertEqual(
                    zero_set(K, (I * J).gens()),
                    X | Y,
                )

                self.assertEqual(
                    zero_set(
                        K,
                        I.intersection(J).gens(),
                    ),
                    X | Y,
                )

    # 04. Irreducibility

    def test_prime_defining_ideals(self):
        R = self.R
        x, y = R.gens()

        examples = [
            (R.ideal(0), 2),
            (R.ideal(y), 1),
            (R.ideal(y - x**2), 1),
            (R.ideal(x * y - 1), 1),
            (R.ideal([x - 2, y - 3]), 0),
        ]

        for I, dimension in examples:
            self.assertTrue(I.is_prime())
            self.assertEqual(I.dimension(), dimension)

    def test_reducible_and_nonreduced_ideals(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal(x * y)

        self.assertEqual(I.radical(), I)
        self.assertFalse(I.is_prime())

        J = R.ideal(x**2)

        self.assertFalse(J.is_prime())
        self.assertNotEqual(J, J.radical())
        self.assertEqual(J.radical(), R.ideal(x))
        self.assertTrue(J.radical().is_prime())

    def test_field_dependent_irreducibility(self):
        R = self.R
        x, y = R.gens()

        self.assertTrue(R.ideal([x**2 + 1, y]).is_prime())

        for p in [3, 5, 7, 13, 17]:
            with self.subTest(characteristic=p):
                S = PolynomialRing(
                    GF(p),
                    names=("u", "v"),
                )

                u, v = S.gens()

                I = S.ideal([u**2 + 1, v])

                self.assertEqual(
                    I.is_prime(),
                    p % 4 == 3,
                )

    # 05. Irreducible decomposition

    def verify_decomposition(self, I, expected):
        R = I.ring()

        components = list(I.minimal_associated_primes())

        self.assertEqual(
            len(components),
            len(expected),
        )

        reconstructed = R.ideal(1)

        for P in components:
            self.assertTrue(P.is_prime())
            self.assertTrue(any(P == Q for Q in expected))

            reconstructed = reconstructed.intersection(P)

        for Q in expected:
            self.assertTrue(any(P == Q for P in components))

        self.assertEqual(
            reconstructed,
            I.radical(),
        )

        return components

    def test_line_decomposition(self):
        R = self.R
        x, y = R.gens()

        self.verify_decomposition(
            R.ideal(x * y),
            [R.ideal(x), R.ideal(y)],
        )

        self.verify_decomposition(
            R.ideal(x * y * (x - y)),
            [
                R.ideal(x),
                R.ideal(y),
                R.ideal(x - y),
            ],
        )

    def test_nonreduced_decomposition(self):
        R = self.R
        x, y = R.gens()

        self.verify_decomposition(
            R.ideal(x**3 * y**2),
            [R.ideal(x), R.ideal(y)],
        )

    def test_mixed_dimension_decomposition(self):
        R = self.R
        x, y = R.gens()

        P = R.ideal(y)
        Q = R.ideal([x, y - 1])

        I = P.intersection(Q)

        components = self.verify_decomposition(
            I,
            [P, Q],
        )

        self.assertEqual(
            sorted(J.dimension() for J in components),
            [0, 1],
        )

    # 06. Zariski topology

    def test_zariski_closed_sets(self):
        for p in [2, 3, 5, 7, 17, 101]:
            with self.subTest(characteristic=p):
                K = GF(p)

                R = PolynomialRing(
                    K,
                    names=("u", "v"),
                )

                u, v = R.gens()

                A = set(product(K, repeat=2))

                X = zero_set(K, [u])
                Y = zero_set(K, [v])

                self.assertEqual(
                    zero_set(K, [R(0)]),
                    A,
                )

                self.assertEqual(
                    zero_set(K, [R(1)]),
                    set(),
                )

                self.assertEqual(
                    zero_set(K, [u * v]),
                    X | Y,
                )

                self.assertEqual(
                    zero_set(K, [u, v]),
                    X & Y,
                )

    def test_principal_open_sets(self):
        for p in [2, 3, 5, 7, 17, 101]:
            with self.subTest(characteristic=p):
                K = GF(p)

                R = PolynomialRing(
                    K,
                    names=("u", "v"),
                )

                u, v = R.gens()

                A = set(product(K, repeat=2))

                D_u = A - zero_set(K, [u])
                D_v = A - zero_set(K, [v])
                D_uv = A - zero_set(K, [u * v])

                self.assertEqual(
                    D_uv,
                    D_u & D_v,
                )

                self.assertEqual(
                    len(D_u),
                    p * (p - 1),
                )

                self.assertEqual(
                    len(D_uv),
                    (p - 1) ** 2,
                )

    def test_zariski_closure_via_saturation(self):
        R = self.R
        x, y = R.gens()

        S, _ = R.ideal(0).saturation(R.ideal(x))

        self.assertEqual(S, R.ideal(0))

        T, _ = R.ideal(x * y).saturation(R.ideal(x))

        self.assertEqual(T, R.ideal(y))

    # 07. Rational and algebraic points

    def test_rational_points(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2 - 1, y - x])

        points = {(point[x], point[y]) for point in I.variety(ring=QQ)}

        self.assertEqual(
            points,
            {(1, 1), (-1, -1)},
        )

    def test_irrational_and_complex_points(self):
        R = self.R
        x, y = R.gens()

        for c in [2, -1]:
            with self.subTest(constant=c):
                I = R.ideal([x**2 - c, y - x])

                self.assertEqual(
                    len(I.variety(ring=QQ)),
                    0,
                )

                points = I.variety(ring=QQbar)

                self.assertEqual(len(points), 2)

                for point in points:
                    a, b = point[x], point[y]

                    self.assertEqual(a**2, c)
                    self.assertEqual(a, b)

    def test_roots_of_unity_and_multiplicity(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**5 - 1, y - x**2])

        self.assertEqual(
            len(I.variety(ring=QQ)),
            1,
        )

        points = I.variety(ring=QQbar)

        self.assertEqual(len(points), 5)

        for point in points:
            a, b = point[x], point[y]

            self.assertEqual(a**5, 1)
            self.assertEqual(b, a**2)

        J = R.ideal([x**3, y**2])

        self.assertEqual(
            len(J.variety(ring=QQbar)),
            1,
        )

        self.assertNotEqual(J, J.radical())

    def test_rational_circle_parametrization(self):
        points = set()

        for n in range(-20, 21):
            t = QQ(n) / 7

            a = (1 - t**2) / (1 + t**2)
            b = 2 * t / (1 + t**2)

            self.assertEqual(a**2 + b**2, 1)

            points.add((a, b))

        self.assertEqual(len(points), 41)

    # 08. Finite field varieties

    def test_finite_affine_point_counts(self):
        for p in [2, 3, 5, 7, 17, 101]:
            with self.subTest(characteristic=p):
                K = GF(p)

                R = PolynomialRing(
                    K,
                    names=("u", "v"),
                )

                u, v = R.gens()

                examples = [
                    ([R(0)], p**2),
                    ([v - u**2], p),
                    ([u * v - 1], p - 1),
                    ([u * v], 2 * p - 1),
                ]

                for equations, expected in examples:
                    self.assertEqual(
                        len(zero_set(K, equations)),
                        expected,
                    )

    def test_finite_field_circle_counts(self):
        for p in [3, 5, 7, 11, 13, 17, 101]:
            with self.subTest(characteristic=p):
                K = GF(p)

                R = PolynomialRing(
                    K,
                    names=("u", "v"),
                )

                u, v = R.gens()

                expected = p - 1 if p % 4 == 1 else p + 1

                self.assertEqual(
                    len(
                        zero_set(
                            K,
                            [u**2 + v**2 - 1],
                        )
                    ),
                    expected,
                )

    def test_field_equations_and_extension_fields(self):
        for p in [2, 3, 5, 7, 17]:
            with self.subTest(characteristic=p):
                K = GF(p)

                R = PolynomialRing(
                    K,
                    names=("u", "v"),
                )

                u, v = R.gens()

                I = R.ideal(
                    [
                        u * v - 1,
                        u**p - u,
                        v**p - v,
                    ]
                )

                self.assertEqual(I.dimension(), 0)
                self.assertEqual(I.radical(), I)

                actual = {(point[u], point[v]) for point in I.variety(ring=K)}

                expected = zero_set(K, [u * v - 1])

                self.assertEqual(actual, expected)
                self.assertEqual(len(actual), p - 1)

        for p, n in [(2, 8), (3, 4), (5, 4), (7, 2)]:
            with self.subTest(p=p, n=n):
                K = GF(p**n, "a")

                points = {(a, 1 / a) for a in K if a != 0}

                self.assertEqual(
                    len(points),
                    p**n - 1,
                )

                for a, b in points:
                    self.assertEqual(a * b, 1)

    # 09. Polynomial maps and morphisms

    def test_polynomial_parametrizations(self):
        R = self.R
        x, y = R.gens()

        T = PolynomialRing(QQ, "t")
        t = T.gen()

        phi = R.hom([t, t**2], T)
        psi = R.hom([t**2, t**3], T)

        self.assertEqual(phi(y - x**2), 0)
        self.assertEqual(psi(y**2 - x**3), 0)

        f = x**2 + y
        g = x - y + 1

        self.assertEqual(phi(f + g), phi(f) + phi(g))
        self.assertEqual(phi(f * g), phi(f) * phi(g))
        self.assertEqual(phi(R(1)), T(1))

        for n in range(-20, 21):
            a = QQ(n)

            self.assertEqual(
                (a**3) ** 2 - (a**2) ** 3,
                0,
            )

    def test_polynomial_automorphism(self):
        R = self.R
        x, y = R.gens()

        F = R.hom([x + y**2, y], R)
        G = R.hom([x - y**2, y], R)

        examples = [
            x,
            y,
            x + y,
            x * y,
            x**3 + y**2 + 1,
        ]

        for f in examples:
            self.assertEqual(F(G(f)), f)
            self.assertEqual(G(F(f)), f)

    def test_finite_field_polynomial_bijections(self):
        checks = 0

        for p in [2, 3, 5, 7, 17, 101]:
            with self.subTest(characteristic=p):
                K = GF(p)

                for a, b in product(K, repeat=2):
                    u = a + b**2
                    v = b

                    self.assertEqual(
                        (u - v**2, v),
                        (a, b),
                    )

                    checks += 1

        self.assertEqual(checks, 10577)


if __name__ == "__main__":
    unittest.main()
