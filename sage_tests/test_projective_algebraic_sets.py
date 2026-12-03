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


class TestProjectiveUnion(unittest.TestCase):
    """Validate unions of projective algebraic sets."""

    def setUp(self):
        self.P = ProjectiveSpace(QQ, 2, names=("x", "y", "z"))
        self.R = self.P.coordinate_ring()
        self.x, self.y, self.z = self.R.gens()

    def test_union_of_two_lines(self):
        x, y = self.x, self.y
        I = self.R.ideal(x)
        J = self.R.ideal(y)

        U = I.intersection(J)

        self.assertEqual(U, self.R.ideal(x * y))
        self.assertEqual(self.P.subscheme(U.gens()).dimension(), 1)

    def test_intersection_and_product_of_ideals(self):
        x, y = self.x, self.y
        I = self.R.ideal(x)
        J = self.R.ideal(x, y)

        self.assertEqual(I.intersection(J), I)
        self.assertEqual(I * J, self.R.ideal(x**2, x * y))
        self.assertNotEqual(I.intersection(J), I * J)

    def test_equal_radicals_of_distinct_ideals(self):
        x, y = self.x, self.y
        I = self.R.ideal(x)
        J = self.R.ideal(x, y)

        self.assertEqual(
            I.intersection(J).radical(),
            (I * J).radical(),
        )

    def test_union_of_line_and_conic(self):
        x, y, z = self.x, self.y, self.z
        f = x * z - y**2

        I = self.R.ideal(z)
        J = self.R.ideal(f)
        U = I.intersection(J)

        self.assertEqual(U, self.R.ideal(z * f))
        self.assertEqual((z * f).total_degree(), 3)
        self.assertEqual(self.P.subscheme(U.gens()).dimension(), 1)

    def test_union_of_three_lines(self):
        x, y, z = self.x, self.y, self.z

        U = self.R.ideal(x).intersection(self.R.ideal(y)).intersection(self.R.ideal(z))

        self.assertEqual(U, self.R.ideal(x * y * z))

    def test_union_of_coordinate_points(self):
        x, y, z = self.x, self.y, self.z

        I = self.R.ideal(y, z)
        J = self.R.ideal(x, z)
        K = self.R.ideal(x, y)

        U = I.intersection(J).intersection(K)

        self.assertEqual(U, self.R.ideal(x * y, x * z, y * z))
        self.assertEqual(self.P.subscheme(U.gens()).dimension(), 0)

    def test_union_algebraic_identities(self):
        x, y, z = self.x, self.y, self.z

        I = self.R.ideal(x)
        J = self.R.ideal(y)
        K = self.R.ideal(z)
        zero = self.R.ideal(0)
        unit = self.R.ideal(1)

        self.assertEqual(I.intersection(J), J.intersection(I))
        self.assertEqual(
            I.intersection(J).intersection(K),
            I.intersection(J.intersection(K)),
        )
        self.assertEqual(I.intersection(I), I)
        self.assertEqual(I.intersection(I + J), I)
        self.assertEqual(I.intersection(zero), zero)
        self.assertEqual(I.intersection(unit), I)

    def test_finite_field_union_counts(self):
        for p in (2, 3, 5, 7, 17, 101):
            with self.subTest(p=p):
                P = ProjectiveSpace(GF(p), 2, names=("x", "y", "z"))

                two_lines = 0
                three_lines = 0
                line_conic = 0

                for point in P:
                    a, b, c = tuple(point)

                    self.assertEqual(
                        a * b == 0,
                        a == 0 or b == 0,
                    )
                    self.assertEqual(
                        a * b * c == 0,
                        a == 0 or b == 0 or c == 0,
                    )
                    self.assertEqual(
                        c * (a * c - b**2) == 0,
                        c == 0 or a * c - b**2 == 0,
                    )

                    two_lines += int(a * b == 0)
                    three_lines += int(a * b * c == 0)
                    line_conic += int(c * (a * c - b**2) == 0)

                self.assertEqual(two_lines, 2 * p + 1)
                self.assertEqual(three_lines, 3 * p)
                self.assertEqual(line_conic, 2 * p + 1)


class TestProjectiveIntersection(unittest.TestCase):
    """Validate intersections of projective algebraic sets."""

    def setUp(self):
        self.P = ProjectiveSpace(QQ, 2, names=("x", "y", "z"))
        self.R = self.P.coordinate_ring()
        self.x, self.y, self.z = self.R.gens()
        self.f = self.x * self.z - self.y**2

    def test_intersection_of_two_lines(self):
        x, y = self.x, self.y

        I = self.R.ideal(x) + self.R.ideal(y)

        self.assertEqual(I, self.R.ideal(x, y))
        self.assertEqual(self.P.subscheme(I.gens()).dimension(), 0)

    def test_intersection_of_three_lines(self):
        x, y, z = self.x, self.y, self.z

        I = self.R.ideal(x) + self.R.ideal(y) + self.R.ideal(z)

        self.assertEqual(I, self.R.ideal(x, y, z))
        self.assertEqual(I.radical(), I)

    def test_secant_line_and_conic(self):
        x, y, z = self.x, self.y, self.z

        I = self.R.ideal(self.f, x - z)

        self.assertEqual(I, self.R.ideal(x - z, y**2 - z**2))
        self.assertEqual(I.radical(), I)

        J = self.R.ideal(x - z, y - z)
        K = self.R.ideal(x - z, y + z)

        self.assertEqual(I, J.intersection(K))

    def test_tangent_line_and_conic(self):
        x, y = self.x, self.y

        I = self.R.ideal(self.f, x)

        self.assertEqual(I, self.R.ideal(x, y**2))
        self.assertEqual(I.radical(), self.R.ideal(x, y))
        self.assertNotEqual(I, I.radical())

        Q = self.R.quotient(I)

        self.assertNotEqual(Q(y), 0)
        self.assertEqual(Q(y) ** 2, 0)

    def test_external_line_and_conic(self):
        from sage.all import QQbar

        x, y, z = self.x, self.y, self.z

        I = self.R.ideal(self.f, x + z)

        self.assertEqual(I, self.R.ideal(x + z, y**2 + z**2))
        self.assertEqual(self.P.subscheme(I.gens()).dimension(), 0)

        roots = (QQbar(-1).sqrt(), -QQbar(-1).sqrt())

        self.assertEqual(len(set(roots)), 2)

        for root in roots:
            self.assertEqual(root**2 + 1, 0)
            for polynomial in I.gens():
                self.assertEqual(polynomial(-1, root, 1), 0)

    def test_intersection_of_reducible_conics(self):
        x, y, z = self.x, self.y, self.z

        I = self.R.ideal(x**2 - z**2, y**2 - z**2)

        point_ideals = [
            self.R.ideal(x - a * z, y - b * z) for a in (-1, 1) for b in (-1, 1)
        ]

        J = point_ideals[0]

        for point_ideal in point_ideals[1:]:
            J = J.intersection(point_ideal)

        self.assertEqual(I, J)
        self.assertEqual(I.radical(), I)
        self.assertEqual(self.P.subscheme(I.gens()).dimension(), 0)

    def test_intersection_algebraic_identities(self):
        x, y, z = self.x, self.y, self.z

        I = self.R.ideal(x)
        J = self.R.ideal(y)
        K = self.R.ideal(z)
        zero = self.R.ideal(0)
        unit = self.R.ideal(1)

        self.assertEqual(I + J, J + I)
        self.assertEqual((I + J) + K, I + (J + K))
        self.assertEqual(I + I, I)
        self.assertEqual(I + I.intersection(J), I)
        self.assertEqual(I + zero, I)
        self.assertEqual(I + unit, unit)

    def test_finite_field_intersection_counts(self):
        for p in (2, 3, 5, 7, 17, 101):
            with self.subTest(p=p):
                P = ProjectiveSpace(GF(p), 2, names=("x", "y", "z"))

                counts = [0] * 6

                for point in P:
                    a, b, c = tuple(point)
                    f = a * c - b**2

                    conditions = (
                        a == 0 and b == 0,
                        a == 0 and b == 0 and c == 0,
                        f == 0 and a == c,
                        f == 0 and a == 0,
                        f == 0 and a + c == 0,
                        a**2 == c**2 and b**2 == c**2,
                    )

                    for index, condition in enumerate(conditions):
                        counts[index] += int(condition)

                external = 1 if p == 2 else 2 if p % 4 == 1 else 0

                expected = [
                    1,
                    0,
                    1 if p == 2 else 2,
                    1,
                    external,
                    1 if p == 2 else 4,
                ]

                self.assertEqual(counts, expected)


class TestProjectiveEmptySetsAndSaturation(unittest.TestCase):
    """Validate projective emptiness and ideal saturation."""

    def setUp(self):
        self.P = ProjectiveSpace(QQ, 2, names=("x", "y", "z"))
        self.R = self.P.coordinate_ring()
        self.x, self.y, self.z = self.R.gens()
        self.M = self.R.ideal(self.x, self.y, self.z)
        self.zero = self.R.ideal(0)
        self.unit = self.R.ideal(1)

    def test_irrelevant_ideal(self):
        self.assertEqual(self.M.radical(), self.M)
        self.assertEqual(self.M.dimension(), 0)
        self.assertNotEqual(self.M, self.unit)

        for variable in self.R.gens():
            self.assertIn(variable, self.M)

    def test_unit_ideal(self):
        self.assertIn(self.R.one(), self.unit)
        self.assertEqual(self.unit.radical(), self.unit)

        for variable in self.R.gens():
            self.assertIn(variable, self.unit)

    def test_zero_ideal(self):
        self.assertEqual(self.zero.radical(), self.zero)
        self.assertEqual(self.zero.dimension(), 3)
        self.assertNotIn(self.R.one(), self.zero)
        self.assertEqual(self.P.subscheme([]).dimension(), 2)

    def test_powers_of_irrelevant_ideal(self):
        for exponent in range(1, 5):
            with self.subTest(exponent=exponent):
                I = self.M**exponent

                self.assertEqual(I.radical(), self.M)
                self.assertEqual(I.dimension(), 0)

                for variable in self.R.gens():
                    self.assertIn(variable**exponent, I)

                    if exponent > 1:
                        self.assertNotIn(variable ** (exponent - 1), I)

    def test_pure_power_ideal(self):
        x, y, z = self.x, self.y, self.z
        I = self.R.ideal(x**2, y**3, z**4)

        self.assertEqual(I.radical(), self.M)
        self.assertEqual(I.dimension(), 0)

        Q = self.R.quotient(I)

        for variable, exponent in ((x, 2), (y, 3), (z, 4)):
            with self.subTest(variable=variable):
                self.assertEqual(Q(variable) ** exponent, 0)
                self.assertNotEqual(Q(variable) ** (exponent - 1), 0)

    def test_minimal_containment_exponent(self):
        x, y, z = self.x, self.y, self.z
        I = self.R.ideal(x**2, y**3, z**4)

        witness = x * y**2 * z**3

        self.assertIn(witness, self.M**6)
        self.assertNotIn(witness, I)

        for generator in (self.M**7).gens():
            self.assertIn(generator, I)

    def test_saturation_of_irrelevant_ideal(self):
        for exponent in range(1, 5):
            with self.subTest(exponent=exponent):
                I = self.M**exponent
                saturated, _ = I.saturation(self.M)

                self.assertEqual(saturated, self.unit)

    def test_saturation_of_pure_power_ideal(self):
        x, y, z = self.x, self.y, self.z
        I = self.R.ideal(x**2, y**3, z**4)

        saturated, _ = I.saturation(self.M)

        self.assertEqual(saturated, self.unit)

    def test_removal_of_irrelevant_components(self):
        x = self.x
        J = self.R.ideal(x)
        I = J * self.M

        saturated, _ = I.saturation(self.M)

        self.assertNotEqual(I, J)
        self.assertEqual(saturated, J)
        self.assertEqual(I.radical(), J.radical())

        self.assertNotIn(x, I)
        self.assertIn(x, saturated)

    def test_saturation_idempotence(self):
        x, y, z = self.x, self.y, self.z

        ideals = (
            self.zero,
            self.unit,
            self.M,
            self.M**3,
            self.R.ideal(x) * self.M,
            self.R.ideal(x * z - y**2),
        )

        for I in ideals:
            with self.subTest(ideal=I):
                first, _ = I.saturation(self.M)
                second, _ = first.saturation(self.M)

                self.assertEqual(first, second)

                for generator in I.gens():
                    self.assertIn(generator, first)

    def test_rational_vs_geometric_emptiness(self):
        from sage.all import QQbar

        x, y, z = self.x, self.y, self.z
        I = self.R.ideal(x + z, y**2 + z**2)

        saturated, _ = I.saturation(self.M)

        self.assertNotEqual(saturated, self.unit)
        self.assertEqual(self.P.subscheme(I.gens()).dimension(), 0)

        root = QQbar(-1).sqrt()

        for value in (root, -root):
            for polynomial in I.gens():
                self.assertEqual(polynomial(-1, value, 1), 0)

        self.assertEqual(len({root, -root}), 2)

    def test_finite_field_empty_sets(self):
        for p in (2, 3, 5, 7, 17, 101):
            with self.subTest(p=p):
                P = ProjectiveSpace(GF(p), 2, names=("x", "y", "z"))
                R = P.coordinate_ring()
                x, y, z = R.gens()
                M = R.ideal(x, y, z)

                ideals = (
                    R.ideal(1),
                    M,
                    M**2,
                    M**3,
                    R.ideal(x**2, y**3, z**4),
                    R.ideal(x**3, y**2, z**2),
                    R.ideal(x, y, z**5),
                )

                counts = [0] * len(ideals)
                candidates = 0

                generators = [tuple(I.gens()) for I in ideals]

                for point in P:
                    coordinates = tuple(point)
                    candidates += 1

                    for index, equations in enumerate(generators):
                        member = all(f(*coordinates) == 0 for f in equations)
                        counts[index] += int(member)

                self.assertEqual(candidates, p**2 + p + 1)
                self.assertEqual(counts, [0] * len(ideals))


class TestProjectiveRadicalAndReducedStructure(unittest.TestCase):
    """Validate radical ideals and reduced projective structures."""

    def setUp(self):
        self.P = ProjectiveSpace(QQ, 2, names=("x", "y", "z"))
        self.R = self.P.coordinate_ring()
        self.x, self.y, self.z = self.R.gens()

    def test_radical_of_prime_ideal(self):
        x, y = self.x, self.y

        ideals = (
            self.R.ideal(x),
            self.R.ideal(x, y),
            self.R.ideal(0),
        )

        for I in ideals:
            with self.subTest(ideal=I):
                self.assertTrue(I.is_prime())
                self.assertEqual(I.radical(), I)

    def test_radical_of_double_line(self):
        x = self.x

        I = self.R.ideal(x**2)
        J = self.R.ideal(x)

        self.assertNotEqual(I, J)
        self.assertEqual(I.radical(), J)
        self.assertNotIn(x, I)
        self.assertIn(x**2, I)

        self.assertEqual(
            self.P.subscheme(I.gens()).dimension(),
            self.P.subscheme(J.gens()).dimension(),
        )

    def test_radical_of_higher_powers(self):
        x = self.x
        I = self.R.ideal(x)

        for exponent in range(1, 7):
            with self.subTest(exponent=exponent):
                J = I**exponent

                self.assertEqual(J.radical(), I)
                self.assertIn(x**exponent, J)

                if exponent > 1:
                    self.assertNotIn(x ** (exponent - 1), J)

    def test_radical_of_mixed_monomials(self):
        x, y, z = self.x, self.y, self.z

        cases = (
            (
                self.R.ideal(x**2 * y**3),
                self.R.ideal(x * y),
            ),
            (
                self.R.ideal(x**3 * y**2 * z**4),
                self.R.ideal(x * y * z),
            ),
            (
                self.R.ideal(x**2, y**3),
                self.R.ideal(x, y),
            ),
        )

        for I, expected in cases:
            with self.subTest(ideal=I):
                self.assertEqual(I.radical(), expected)

    def test_radical_idempotence(self):
        x, y, z = self.x, self.y, self.z

        ideals = (
            self.R.ideal(0),
            self.R.ideal(1),
            self.R.ideal(x**2),
            self.R.ideal(x**2, y**3),
            self.R.ideal(x**2 * y**3),
            self.R.ideal(x * z - y**2),
        )

        for I in ideals:
            with self.subTest(ideal=I):
                radical = I.radical()

                self.assertEqual(radical.radical(), radical)

                for generator in I.gens():
                    self.assertIn(generator, radical)

    def test_radical_of_ideal_products(self):
        x, y = self.x, self.y

        I = self.R.ideal(x**2)
        J = self.R.ideal(y**3)

        expected = I.radical().intersection(J.radical())

        self.assertEqual((I * J).radical(), expected)
        self.assertEqual(expected, self.R.ideal(x * y))

    def test_radical_of_ideal_intersections(self):
        x, y = self.x, self.y

        I = self.R.ideal(x**2)
        J = self.R.ideal(x, y**2)

        intersection = I.intersection(J)
        product = I * J

        expected = I.radical().intersection(J.radical())

        self.assertNotEqual(intersection, product)
        self.assertEqual(intersection.radical(), expected)
        self.assertEqual(product.radical(), expected)
        self.assertEqual(expected, self.R.ideal(x))

    def test_nilpotent_elements(self):
        x = self.x

        for exponent in range(2, 7):
            with self.subTest(exponent=exponent):
                I = self.R.ideal(x**exponent)
                Q = self.R.quotient(I)
                a = Q(x)

                self.assertNotEqual(a, 0)
                self.assertEqual(a**exponent, 0)
                self.assertNotEqual(a ** (exponent - 1), 0)

    def test_reduced_quotient_ring(self):
        x, y, z = self.x, self.y, self.z

        I = self.R.ideal(x)
        Q = self.R.quotient(I)

        self.assertEqual(I.radical(), I)
        self.assertTrue(I.is_prime())

        self.assertEqual(Q(x), 0)
        self.assertNotEqual(Q(y), 0)
        self.assertNotEqual(Q(z), 0)
        self.assertNotEqual(Q(y) * Q(z), 0)

    def test_non_reduced_zero_dimensional_scheme(self):
        x, y = self.x, self.y

        I = self.R.ideal(x, y**2)
        J = self.R.ideal(x, y)

        X = self.P.subscheme(I.gens())
        Y = self.P.subscheme(J.gens())

        self.assertEqual(X.dimension(), 0)
        self.assertEqual(Y.dimension(), 0)

        self.assertNotEqual(I, J)
        self.assertEqual(I.radical(), J)

        Q = self.R.quotient(I)

        self.assertNotEqual(Q(y), 0)
        self.assertEqual(Q(y) ** 2, 0)

    def test_characteristic_dependent_reduction(self):
        for p in (2, 3, 5, 7, 17):
            with self.subTest(p=p):
                P = ProjectiveSpace(GF(p), 2, names=("x", "y", "z"))
                R = P.coordinate_ring()
                x, y, _z = R.gens()

                I = R.ideal(x**2 - y**2)

                if p == 2:
                    self.assertEqual(
                        x**2 - y**2,
                        (x - y) ** 2,
                    )
                    self.assertEqual(I.radical(), R.ideal(x - y))
                    self.assertNotEqual(I.radical(), I)
                else:
                    expected = R.ideal(x - y).intersection(R.ideal(x + y))

                    self.assertEqual(I, expected)
                    self.assertEqual(I.radical(), I)

    def test_finite_field_point_set_equivalence(self):
        for p in (2, 3, 5, 7, 17, 101):
            with self.subTest(p=p):
                P = ProjectiveSpace(GF(p), 2, names=("x", "y", "z"))
                R = P.coordinate_ring()
                x, y, z = R.gens()

                pairs = (
                    (
                        R.ideal(x**2),
                        R.ideal(x),
                        p + 1,
                    ),
                    (
                        R.ideal(x**2 * y**3),
                        R.ideal(x * y),
                        2 * p + 1,
                    ),
                    (
                        R.ideal(x, y**2),
                        R.ideal(x, y),
                        1,
                    ),
                    (
                        R.ideal((x * z - y**2) ** 2),
                        R.ideal(x * z - y**2),
                        p + 1,
                    ),
                )

                points = [tuple(point) for point in P]

                self.assertEqual(len(points), p**2 + p + 1)

                for I, J, expected in pairs:
                    self.assertEqual(I.radical(), J)

                    original = {
                        point
                        for point in points
                        if all(f(*point) == 0 for f in I.gens())
                    }

                    reduced = {
                        point
                        for point in points
                        if all(f(*point) == 0 for f in J.gens())
                    }

                    self.assertEqual(original, reduced)
                    self.assertEqual(len(original), expected)


class TestProjectiveFiniteFields(unittest.TestCase):
    """Validate projective algebraic sets over finite fields."""

    PRIME_FIELDS = (2, 3, 5, 7, 17, 101)
    EXTENSION_FIELDS = (4, 8, 9, 16, 25, 49, 81)
    LARGE_FIELDS = (256, 625)

    @staticmethod
    def normalize(coordinates):
        """Normalize the first nonzero coordinate to one."""
        for value in coordinates:
            if value != 0:
                return tuple(entry / value for entry in coordinates)

        raise ValueError("The zero vector is not a projective point")

    @staticmethod
    def independent_points(field, dimension):
        """Enumerate normalized projective representatives."""
        from itertools import product

        elements = tuple(field)
        zero = field.zero()
        one = field.one()

        for pivot in range(dimension + 1):
            prefix = (zero,) * pivot + (one,)

            for tail in product(
                elements,
                repeat=dimension - pivot,
            ):
                yield prefix + tail

    @staticmethod
    def plane(field):
        """Construct a projective plane and its coordinate ring."""
        space = ProjectiveSpace(
            field,
            2,
            names=("x", "y", "z"),
        )

        ring = space.coordinate_ring()
        return space, ring, ring.gens()

    @staticmethod
    def point_set(space, equations):
        """Return normalized points satisfying every equation."""
        return {
            TestProjectiveFiniteFields.normalize(tuple(point))
            for point in space
            if all(equation(*tuple(point)) == 0 for equation in equations)
        }

    def test_prime_field_projective_cardinality(self):
        for q in self.PRIME_FIELDS:
            field = GF(q, "a")

            for dimension in (1, 2):
                with self.subTest(q=q, dimension=dimension):
                    space = ProjectiveSpace(field, dimension)

                    expected = sum(q**i for i in range(dimension + 1))

                    actual = sum(1 for _ in space)

                    self.assertEqual(actual, expected)

    def test_extension_field_projective_cardinality(self):
        for q in self.EXTENSION_FIELDS:
            field = GF(q, "a")

            for dimension in (1, 2):
                with self.subTest(q=q, dimension=dimension):
                    self.assertGreater(field.degree(), 1)

                    space = ProjectiveSpace(field, dimension)

                    expected = (q ** (dimension + 1) - 1) // (q - 1)

                    self.assertEqual(
                        sum(1 for _ in space),
                        expected,
                    )

    def test_independent_projective_point_enumeration(self):
        fields = self.PRIME_FIELDS + self.EXTENSION_FIELDS

        for q in fields:
            with self.subTest(q=q):
                field = GF(q, "a")
                space = ProjectiveSpace(field, 2)

                independent = set(self.independent_points(field, 2))

                sage_points = {self.normalize(tuple(point)) for point in space}

                self.assertEqual(
                    len(independent),
                    q**2 + q + 1,
                )

                self.assertEqual(independent, sage_points)

    def test_extension_field_coordinate_scaling(self):
        for q in self.EXTENSION_FIELDS:
            field = GF(q, "a")
            space = ProjectiveSpace(field, 2)

            a = field.gen()

            representatives = [
                (field.one(), a, field.zero()),
                (field.zero(), field.one(), a),
                (a, field.one(), a + 1),
                (field.zero(), field.zero(), field.one()),
            ]

            for coordinates in representatives:
                expected = self.normalize(coordinates)

                for scalar in field:
                    if scalar == 0:
                        continue

                    scaled = tuple(scalar * value for value in coordinates)

                    with self.subTest(q=q, scalar=scalar):
                        self.assertEqual(
                            self.normalize(scaled),
                            expected,
                        )

                        self.assertEqual(
                            space(scaled),
                            space(coordinates),
                        )

    def test_extension_field_projective_lines(self):
        for q in self.EXTENSION_FIELDS:
            with self.subTest(q=q):
                field = GF(q, "a")
                space, _, (x, y, z) = self.plane(field)

                a = field.gen()

                equations = [
                    x,
                    y,
                    z,
                    x + a * y + z,
                ]

                for equation in equations:
                    points = self.point_set(
                        space,
                        [equation],
                    )

                    self.assertEqual(len(points), q + 1)

    def test_extension_field_conic_parametrization(self):
        for q in self.EXTENSION_FIELDS:
            with self.subTest(q=q):
                field = GF(q, "a")
                space, _, (x, y, z) = self.plane(field)

                actual = self.point_set(
                    space,
                    [x * z - y**2],
                )

                expected = {
                    self.normalize((s**2, s * t, t**2))
                    for s, t in self.independent_points(
                        field,
                        1,
                    )
                }

                self.assertEqual(len(expected), q + 1)
                self.assertEqual(actual, expected)

    def test_extension_field_union_of_two_lines(self):
        for q in self.EXTENSION_FIELDS:
            with self.subTest(q=q):
                field = GF(q, "a")
                space, _, (x, y, _) = self.plane(field)

                first = self.point_set(space, [x])
                second = self.point_set(space, [y])

                union = self.point_set(space, [x * y])

                self.assertEqual(len(first & second), 1)
                self.assertEqual(len(union), 2 * q + 1)
                self.assertEqual(union, first | second)

    def test_extension_field_union_of_three_lines(self):
        for q in self.EXTENSION_FIELDS:
            with self.subTest(q=q):
                field = GF(q, "a")
                space, _, (x, y, z) = self.plane(field)

                first = self.point_set(space, [x])
                second = self.point_set(space, [y])
                third = self.point_set(space, [z])

                union = self.point_set(space, [x * y * z])

                self.assertEqual(len(union), 3 * q)
                self.assertEqual(
                    union,
                    first | second | third,
                )

                self.assertFalse(first & second & third)

    def test_extension_field_nonreduced_point_sets(self):
        for q in self.EXTENSION_FIELDS:
            with self.subTest(q=q):
                field = GF(q, "a")
                space, ring, (x, _, _) = self.plane(field)

                reduced = ring.ideal(x)
                nonreduced = ring.ideal(x**2)

                self.assertNotEqual(reduced, nonreduced)

                self.assertEqual(
                    nonreduced.radical(),
                    reduced,
                )

                first = self.point_set(space, [x])
                second = self.point_set(space, [x**2])

                self.assertEqual(first, second)
                self.assertEqual(len(second), q + 1)

                quotient = ring.quotient(nonreduced)
                nilpotent = quotient(x)

                self.assertNotEqual(nilpotent, 0)
                self.assertEqual(nilpotent**2, 0)

    def test_characteristic_dependent_intersections(self):
        fields = (
            2,
            3,
            4,
            5,
            7,
            9,
            25,
            27,
            49,
            81,
            256,
        )

        for q in fields:
            with self.subTest(q=q):
                field = GF(q, "a")
                space, _, (x, y, z) = self.plane(field)

                actual = self.point_set(
                    space,
                    [x + z, x * z - y**2],
                )

                expected = {
                    self.normalize((-field.one(), root, field.one()))
                    for root in field
                    if root**2 == -field.one()
                }

                if field.characteristic() == 2:
                    expected_count = 1
                elif q % 4 == 1:
                    expected_count = 2
                else:
                    expected_count = 0

                self.assertEqual(
                    len(actual),
                    expected_count,
                )

                self.assertEqual(actual, expected)

    def test_finite_field_projective_vanishing_ideals(self):
        fields = (2, 3, 4, 5, 7, 8, 9, 16, 25)

        for q in fields:
            with self.subTest(q=q):
                field = GF(q, "a")
                space, ring, (x, y, z) = self.plane(field)

                generators = [
                    x**q * y - x * y**q,
                    x**q * z - x * z**q,
                    y**q * z - y * z**q,
                ]

                ideal = ring.ideal(generators)

                self.assertTrue(
                    all(polynomial.is_homogeneous() for polynomial in generators)
                )

                self.assertEqual(ideal.dimension(), 1)

                scheme = space.subscheme(generators)

                self.assertEqual(scheme.dimension(), 0)

                actual = self.point_set(space, generators)

                self.assertEqual(
                    len(actual),
                    q**2 + q + 1,
                )

    def test_large_extension_field_conics(self):
        for q in self.LARGE_FIELDS:
            with self.subTest(q=q):
                field = GF(q, "a")
                space, _, (x, y, z) = self.plane(field)

                count = 0
                conic_count = 0
                equation = x * z - y**2

                for point in space:
                    count += 1

                    if equation(*tuple(point)) == 0:
                        conic_count += 1

                self.assertEqual(count, q**2 + q + 1)
                self.assertEqual(conic_count, q + 1)


if __name__ == "__main__":
    unittest.main()
