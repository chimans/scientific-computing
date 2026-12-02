"""Projective algebraic sets and homogeneous scheme structures."""

import unittest

from sage.all import GF, QQ, ProjectiveSpace


class TestProjectiveAlgebraicConstruction(unittest.TestCase):
    """Construction of projective algebraic schemes."""

    def setUp(self):
        self.P = ProjectiveSpace(
            QQ,
            2,
            names=("x", "y", "z"),
        )

        self.R = self.P.coordinate_ring()
        self.x, self.y, self.z = self.R.gens()

        self.f = self.x * self.z - self.y**2
        self.g = self.x**2 - self.z**2

    def test_ambient_projective_space(self):
        self.assertEqual(self.P.dimension(), 2)
        self.assertEqual(self.P.base_ring(), QQ)
        self.assertEqual(self.R.ngens(), 3)
        self.assertEqual(self.R.base_ring(), QQ)

    def test_projective_line(self):
        L = self.P.subscheme([self.z])

        self.assertEqual(
            L.defining_ideal(),
            self.R.ideal(self.z),
        )

        self.assertEqual(L.dimension(), 1)
        self.assertEqual(L.degree(), 1)

    def test_projective_conic(self):
        C = self.P.subscheme([self.f])

        self.assertEqual(
            C.defining_ideal(),
            self.R.ideal(self.f),
        )

        self.assertEqual(C.dimension(), 1)
        self.assertEqual(C.degree(), 2)

    def test_projective_cubic(self):
        x, y, z = self.R.gens()

        f = y**2 * z - x**3 + x * z**2

        E = self.P.subscheme([f])

        self.assertEqual(
            E.defining_ideal(),
            self.R.ideal(f),
        )

        self.assertEqual(E.dimension(), 1)
        self.assertEqual(E.degree(), 3)

    def test_projective_point(self):
        X = self.P.subscheme([self.x, self.y])

        self.assertEqual(
            X.defining_ideal(),
            self.R.ideal(self.x, self.y),
        )

        self.assertEqual(X.dimension(), 0)
        self.assertEqual(X.degree(), 1)

        self.assertEqual(
            tuple(X([0, 0, 1])),
            (0, 0, 1),
        )

    def test_multiple_homogeneous_equations(self):
        X = self.P.subscheme([self.f, self.g])

        I = X.defining_ideal()

        self.assertEqual(
            I,
            self.R.ideal(self.f, self.g),
        )

        self.assertEqual(X.dimension(), 0)

        G = I.groebner_basis()

        self.assertEqual(
            self.R.ideal(list(G)),
            I,
        )

        for polynomial in G:
            self.assertTrue(polynomial.is_homogeneous())

    def test_zero_ideal_subscheme(self):
        X = self.P.subscheme([self.R(0)])

        self.assertEqual(
            X.defining_ideal(),
            self.R.ideal(0),
        )

        self.assertEqual(
            X.dimension(),
            self.P.dimension(),
        )

    def test_homogeneous_defining_equations(self):
        x, y, z = self.R.gens()

        systems = [
            [z],
            [self.f],
            [y**2 * z - x**3 + x * z**2],
            [x, y],
            [self.f, self.g],
        ]

        for equations in systems:
            with self.subTest(equations=equations):
                X = self.P.subscheme(equations)

                for polynomial in X.defining_polynomials():
                    self.assertTrue(polynomial.is_homogeneous())

    def test_nonhomogeneous_equation_rejection(self):
        f = self.x**2 + self.y + 1

        self.assertFalse(f.is_homogeneous())

        with self.assertRaises((ValueError, TypeError)):
            self.P.subscheme([f])

    def test_homogeneous_coordinate_ring_relations(self):
        C = self.P.subscheme([self.f])

        A = self.R.quotient(C.defining_ideal())

        a, b, c = A.gens()

        self.assertEqual(a * c, b**2)
        self.assertEqual(A(self.f), 0)

        self.assertNotEqual(A(self.g), 0)
        self.assertNotEqual(a, 0)
        self.assertNotEqual(b, 0)
        self.assertNotEqual(c, 0)

    def test_projective_dimension_consistency(self):
        x, y, z = self.R.gens()

        examples = [
            ("line", [z], 1),
            ("conic", [self.f], 1),
            ("cubic", [y**2 * z - x**3 + x * z**2], 1),
            ("point", [x, y], 0),
            ("multiple_equations", [self.f, self.g], 0),
            ("ambient", [self.R(0)], 2),
        ]

        for name, equations, expected in examples:
            with self.subTest(name=name):
                X = self.P.subscheme(equations)

                I = X.defining_ideal()

                self.assertEqual(
                    X.dimension(),
                    expected,
                )

                self.assertEqual(
                    I.dimension(),
                    expected + 1,
                )

    def test_finite_field_projective_construction(self):
        for p in (2, 3, 5, 7, 17, 101):
            with self.subTest(characteristic=p):
                K = GF(p)

                P = ProjectiveSpace(
                    K,
                    2,
                    names=("u", "v", "w"),
                )

                R = P.coordinate_ring()

                u, v, w = R.gens()

                f = u * w - v**2
                g = u**2 - w**2

                L = P.subscheme([w])
                C = P.subscheme([f])
                X = P.subscheme([u, v])
                Y = P.subscheme([f, g])

                self.assertEqual(P.dimension(), 2)

                self.assertEqual(L.dimension(), 1)
                self.assertEqual(C.dimension(), 1)
                self.assertEqual(X.dimension(), 0)
                self.assertEqual(Y.dimension(), 0)

                self.assertEqual(C.degree(), 2)

                self.assertEqual(
                    C.defining_ideal(),
                    R.ideal(f),
                )

                self.assertEqual(
                    Y.defining_ideal(),
                    R.ideal(f, g),
                )


class TestProjectivePointMembership(unittest.TestCase):
    """Point membership and projective coordinate invariance."""

    def setUp(self):
        self.P = ProjectiveSpace(QQ, 2, names=("x", "y", "z"))
        self.R = self.P.coordinate_ring()
        self.x, self.y, self.z = self.R.gens()

        x, y, z = self.R.gens()

        self.L = self.P.subscheme([z])
        self.C = self.P.subscheme([x * z - y**2])
        self.E = self.P.subscheme([y**2 * z - x**3 + x * z**2])
        self.X = self.P.subscheme([x, y])

    @staticmethod
    def equation_membership(scheme, coordinates):
        point = scheme.ambient_space()(coordinates)

        return all(f(*tuple(point)) == 0 for f in scheme.defining_polynomials())

    @staticmethod
    def sage_membership(scheme, coordinates):
        try:
            scheme(coordinates)
        except (ValueError, TypeError):
            return False

        return True

    def verify_membership(self, scheme, coordinates, expected):
        self.assertEqual(
            self.equation_membership(scheme, coordinates),
            expected,
        )

        self.assertEqual(
            self.sage_membership(scheme, coordinates),
            expected,
        )

    def test_line_point_membership(self):
        cases = [
            ((1, 0, 0), True),
            ((0, 1, 0), True),
            ((2, 3, 0), True),
            ((0, 0, 1), False),
            ((1, 1, 1), False),
        ]

        for coordinates, expected in cases:
            with self.subTest(coordinates=coordinates):
                self.verify_membership(self.L, coordinates, expected)

    def test_conic_point_membership(self):
        cases = [
            ((1, 1, 1), True),
            ((4, 2, 1), True),
            ((1, 0, 0), True),
            ((0, 0, 1), True),
            ((1, 0, 1), False),
        ]

        for coordinates, expected in cases:
            with self.subTest(coordinates=coordinates):
                self.verify_membership(self.C, coordinates, expected)

    def test_cubic_point_membership(self):
        cases = [
            ((0, 1, 0), True),
            ((0, 0, 1), True),
            ((1, 0, 1), True),
            ((-1, 0, 1), True),
            ((1, 1, 1), False),
        ]

        for coordinates, expected in cases:
            with self.subTest(coordinates=coordinates):
                self.verify_membership(self.E, coordinates, expected)

    def test_zero_dimensional_point_membership(self):
        cases = [
            ((0, 0, 1), True),
            ((0, 0, 7), True),
            ((0, 0, -3), True),
            ((1, 0, 0), False),
            ((0, 1, 1), False),
        ]

        for coordinates, expected in cases:
            with self.subTest(coordinates=coordinates):
                self.verify_membership(self.X, coordinates, expected)

    def test_projective_scaling_invariance(self):
        cases = [
            (self.L, (1, 2, 0), True),
            (self.L, (1, 2, 3), False),
            (self.C, (4, 2, 1), True),
            (self.C, (1, 0, 1), False),
            (self.E, (1, 0, 1), True),
            (self.E, (1, 1, 1), False),
            (self.X, (0, 0, 1), True),
            (self.X, (1, 0, 1), False),
        ]

        checks = 0

        for scheme, coordinates, expected in cases:
            for n in range(-20, 21):
                if n == 0:
                    continue

                scalar = QQ(n) / 7

                scaled = tuple(scalar * value for value in coordinates)

                self.verify_membership(scheme, scaled, expected)

                checks += 1

        self.assertEqual(checks, 320)

    def test_zero_vector_rejection(self):
        for space in (self.P, self.L, self.C, self.E, self.X):
            with (
                self.subTest(space=space),
                self.assertRaises((ValueError, TypeError)),
            ):
                space([0, 0, 0])

    def test_conic_parametrization(self):
        points = set()
        checks = 0

        for s in range(-10, 11):
            for t in range(-10, 11):
                if s == 0 and t == 0:
                    continue

                coordinates = (s**2, s * t, t**2)

                self.verify_membership(self.C, coordinates, True)

                point = self.P(coordinates)
                values = tuple(point)

                pivot = next(v for v in values if v != 0)

                normalized = tuple(value / pivot for value in values)

                points.add(normalized)
                checks += 1

        self.assertEqual(checks, 440)
        self.assertEqual(len(points), 128)

    def test_exhaustive_finite_field_membership(self):
        primes = (2, 3, 5, 7, 17, 101)

        candidates = 0
        members = 0
        nonmembers = 0

        for p in primes:
            with self.subTest(characteristic=p):
                P = ProjectiveSpace(GF(p), 2, names=("u", "v", "w"))

                u, v, w = P.coordinate_ring().gens()
                C = P.subscheme([u * w - v**2])

                local_candidates = 0
                local_members = 0

                for point in P:
                    coordinates = tuple(point)

                    expected = self.equation_membership(C, coordinates)

                    actual = self.sage_membership(C, coordinates)

                    self.assertEqual(actual, expected)

                    local_candidates += 1
                    local_members += int(expected)

                self.assertEqual(local_candidates, p**2 + p + 1)

                self.assertEqual(local_members, p + 1)

                candidates += local_candidates
                members += local_members
                nonmembers += local_candidates - local_members

        self.assertEqual(
            candidates,
            sum(p**2 + p + 1 for p in primes),
        )

        self.assertEqual(
            members,
            sum(p + 1 for p in primes),
        )

        self.assertEqual(
            nonmembers,
            sum(p**2 for p in primes),
        )

        self.assertEqual(candidates, members + nonmembers)


class TestProjectiveDefiningIdeals(unittest.TestCase):
    """Defining ideals and homogeneous coordinate rings."""

    def setUp(self):
        self.P = ProjectiveSpace(QQ, 2, names=("x", "y", "z"))
        self.R = self.P.coordinate_ring()
        self.x, self.y, self.z = self.R.gens()

        self.f = self.x * self.z - self.y**2
        self.g = self.x**2 - self.z**2

        self.C = self.P.subscheme([self.f])
        self.X = self.P.subscheme([self.f, self.g])

        self.I = self.C.defining_ideal()
        self.J = self.X.defining_ideal()

    def equivalent_generating_systems(self):
        R = self.R
        f, g = self.f, self.g
        x, y, _ = R.gens()

        return [
            R.ideal(f, g),
            R.ideal(g, f),
            R.ideal(2 * f, 3 * g),
            R.ideal(f + g, g),
            R.ideal(f, g, x * f, y * g),
        ]

    def test_defining_ideal_extraction(self):
        self.assertEqual(self.I, self.R.ideal(self.f))

        self.assertEqual(self.J, self.R.ideal(self.f, self.g))

        for ideal in (self.I, self.J):
            for polynomial in ideal.gens():
                self.assertTrue(polynomial.is_homogeneous())

    def test_generator_independence(self):
        for ideal in self.equivalent_generating_systems():
            self.assertEqual(ideal, self.J)

            X = self.P.subscheme(list(ideal.gens()))

            self.assertEqual(X.defining_ideal(), self.J)

    def test_homogeneous_ideal_membership(self):
        R = self.R
        x, y, z = R.gens()
        f = self.f

        members = [
            f,
            x * f,
            y * f,
            z * f,
            f**2,
            (x**2 + y * z) * f,
        ]

        nonmembers = [
            R(1),
            x,
            y,
            z,
            x * z,
            y**2,
        ]

        for polynomial in members:
            self.assertIn(polynomial, self.I)

        for polynomial in nonmembers:
            self.assertNotIn(polynomial, self.I)

        self.assertNotIn(self.g, self.I)
        self.assertIn(self.g, self.J)

    def test_groebner_basis_consistency(self):
        G = self.J.groebner_basis()

        self.assertEqual(self.R.ideal(list(G)), self.J)

        for polynomial in G:
            self.assertTrue(polynomial.is_homogeneous())

        for polynomial in (self.f, self.g):
            self.assertEqual(polynomial.reduce(G), 0)

        for ideal in self.equivalent_generating_systems():
            self.assertEqual(ideal.groebner_basis(), G)

    def test_strict_ideal_inclusion(self):
        for polynomial in self.I.gens():
            self.assertIn(polynomial, self.J)

        self.assertNotIn(self.g, self.I)
        self.assertIn(self.g, self.J)
        self.assertNotEqual(self.I, self.J)

    def test_reverse_geometric_inclusion(self):
        points = [
            (1, 1, 1),
            (1, -1, 1),
            (4, 2, 1),
            (1, 0, 0),
            (0, 0, 1),
        ]

        witnesses = 0

        for coordinates in points:
            on_C = all(f(*coordinates) == 0 for f in self.I.gens())

            on_X = all(f(*coordinates) == 0 for f in self.J.gens())

            self.assertTrue(not on_X or on_C)

            if on_C and not on_X:
                witnesses += 1

        self.assertEqual(witnesses, 3)

    def test_quotient_ring_relations(self):
        A = self.R.quotient(self.I)
        B = self.R.quotient(self.J)

        a, b, c = A.gens()
        u, v, w = B.gens()

        self.assertEqual(a * c, b**2)
        self.assertEqual(u * w, v**2)
        self.assertEqual(u**2, w**2)

        self.assertEqual(A(self.f), 0)
        self.assertNotEqual(A(self.g), 0)

        self.assertEqual(B(self.f), 0)
        self.assertEqual(B(self.g), 0)

    def test_finite_field_defining_ideals(self):
        for p in (2, 3, 5, 7, 17, 101):
            with self.subTest(characteristic=p):
                P = ProjectiveSpace(GF(p), 2, names=("u", "v", "w"))

                R = P.coordinate_ring()
                u, v, w = R.gens()

                f = u * w - v**2
                g = u**2 - w**2

                C = P.subscheme([f])
                X = P.subscheme([f, g])

                I = C.defining_ideal()
                J = X.defining_ideal()

                self.assertEqual(I, R.ideal(f))
                self.assertEqual(J, R.ideal(f, g))

                self.assertIn(f, I)
                self.assertIn(f, J)
                self.assertIn(g, J)
                self.assertNotIn(g, I)

                G = J.groebner_basis()

                self.assertEqual(R.ideal(list(G)), J)

                for polynomial in G:
                    self.assertTrue(polynomial.is_homogeneous())

                A = R.quotient(I)
                B = R.quotient(J)

                self.assertEqual(A(f), 0)
                self.assertNotEqual(A(g), 0)
                self.assertEqual(B(f), 0)
                self.assertEqual(B(g), 0)


if __name__ == "__main__":
    unittest.main()
