"""Groebner bases and educational Buchberger algorithms."""

import unittest
from collections import deque
from itertools import combinations, product

from sage.all import GF, QQ, PolynomialRing, QQbar

# Educational computational algebra algorithms


def monic(f):
    """Normalize a nonzero polynomial."""
    return f.parent()(f / f.lc())


def s_polynomial(f, g):
    """Construct the S-polynomial of two nonzero polynomials."""
    R = f.parent()

    m = f.lm().lcm(g.lm())

    a = m // f.lm()
    b = m // g.lm()

    return R((a * f) / f.lc() - (b * g) / g.lc())


def normal_form(f, G):
    """Compute a multivariate division remainder."""
    R = f.parent()

    p = R(f)
    r = R(0)

    while p != 0:
        reduced = False

        for g in G:
            if g != 0 and g.lm().divides(p.lm()):
                m = p.lm() // g.lm()
                c = p.lc() / g.lc()

                p = R(p - c * m * g)
                reduced = True

                break

        if not reduced:
            r += p.lt()
            p -= p.lt()

    return r


def buchberger_criterion(G):
    """Check all pairwise S-polynomial remainders."""
    return all(normal_form(s_polynomial(f, g), G) == 0 for f, g in combinations(G, 2))


def buchberger(F):
    """Compute a Groebner basis using Buchberger's algorithm."""
    G = [monic(f) for f in F if f != 0]

    pairs = deque(combinations(range(len(G)), 2))

    while pairs:
        i, j = pairs.popleft()

        s = s_polynomial(G[i], G[j])
        r = normal_form(s, G)

        if r != 0:
            r = monic(r)

            k = len(G)
            G.append(r)

            for i in range(k):
                pairs.append((i, k))

    return G


def is_reduced(G):
    """Check whether a polynomial basis is reduced."""
    for i, g in enumerate(G):
        if g == 0 or g.lc() != 1:
            return False

        for j, h in enumerate(G):
            if i == j:
                continue

            if any(h.lm().divides(m) for m in g.monomials()):
                return False

    return True


class TestGroebnerBases(unittest.TestCase):
    """Exact computational Groebner basis verification."""

    def setUp(self):
        self.R = PolynomialRing(
            QQ,
            names=("x", "y"),
            order="lex",
        )

        self.x, self.y = self.R.gens()

    def verify_buchberger(self, F):
        R = F[0].parent()

        G = buchberger(F)

        I = R.ideal(F)
        J = R.ideal(G)

        self.assertEqual(I, J)
        self.assertTrue(buchberger_criterion(G))

        reference = list(I.groebner_basis())

        for g in reference:
            self.assertEqual(normal_form(g, G), 0)

        for g in G:
            self.assertEqual(
                normal_form(g, reference),
                0,
            )

        return G

    # 01. Monomial ordering

    def test_lexicographic_order(self):
        R = PolynomialRing(
            QQ,
            names=("x", "y", "z"),
            order="lex",
        )

        x, y, z = R.gens()

        f = x**3 + x * y**3 + y**2 * z**2
        g = x**2 * z + x * y**2

        self.assertEqual(f.lm(), x**3)
        self.assertEqual(g.lm(), x**2 * z)

    def test_degree_lexicographic_order(self):
        R = PolynomialRing(
            QQ,
            names=("x", "y", "z"),
            order="deglex",
        )

        x, y, z = R.gens()

        f = x**3 + x * y**3 + y**2 * z**2
        g = x**2 * z + x * y**2

        self.assertEqual(f.lm(), x * y**3)
        self.assertEqual(g.lm(), x**2 * z)

    def test_degree_reverse_lexicographic_order(self):
        R = PolynomialRing(
            QQ,
            names=("x", "y", "z"),
            order="degrevlex",
        )

        x, y, z = R.gens()

        f = x**3 + x * y**3 + y**2 * z**2
        g = x**2 * z + x * y**2

        self.assertEqual(f.lm(), x * y**3)
        self.assertEqual(g.lm(), x * y**2)

    # 02. Leading terms

    def test_leading_monomial_coefficient_term(self):
        x, y = self.R.gens()

        f = 7 * x**3 * y**2 - 5 * x**2 * y**4 + 3 * x * y + 11

        self.assertEqual(f.lm(), x**3 * y**2)
        self.assertEqual(f.lc(), 7)
        self.assertEqual(f.lt(), 7 * x**3 * y**2)

    def test_monic_normalization(self):
        x, y = self.R.gens()

        f = 7 * x**3 * y**2 + 3 * x * y + 11
        g = monic(f)

        self.assertEqual(g.lc(), 1)
        self.assertEqual(g.lm(), f.lm())
        self.assertEqual(7 * g, f)

    def test_leading_term_multiplication(self):
        x, y = self.R.gens()

        f = 7 * x**3 * y**2 + 3 * x * y + 11
        g = 3 * x**2 + y**3

        self.assertEqual(
            (f * g).lm(),
            f.lm() * g.lm(),
        )

        self.assertEqual(
            (f * g).lc(),
            f.lc() * g.lc(),
        )

        self.assertEqual(
            (f * g).lt(),
            f.lt() * g.lt(),
        )

    # 03. Polynomial reduction

    def test_exact_polynomial_reduction(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x - y, y**2 - 1])

        f = x**3 + x * y + y**2

        self.assertEqual(I.reduce(f), y + 2)

    def test_manual_normal_form(self):
        R = self.R
        x, y = R.gens()

        G = [x - y, y**2 - 1]

        self.assertEqual(
            normal_form(x**3 + x * y + y**2, G),
            y + 2,
        )

        self.assertEqual(
            normal_form(x**2 - 1, G),
            0,
        )

        self.assertEqual(
            normal_form(R(1), G),
            1,
        )

    def test_normal_form_idempotence(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x - y, y**2 - 1])

        f = x**5 + x * y**3 + y**4
        g = x**2 + y

        r = I.reduce(f)

        self.assertEqual(I.reduce(r), r)
        self.assertIn(f - r, I)

        self.assertEqual(
            I.reduce(f + g),
            I.reduce(I.reduce(f) + I.reduce(g)),
        )

        self.assertEqual(
            I.reduce(f * g),
            I.reduce(I.reduce(f) * I.reduce(g)),
        )

    # 04. S-polynomials

    def test_s_polynomial_construction(self):
        R = self.R
        x, y = R.gens()

        f = x**2 - y
        g = x * y - 1

        s = s_polynomial(f, g)

        self.assertEqual(s, x - y**2)
        self.assertIn(s, R.ideal([f, g]))

        m = f.lm().lcm(g.lm())

        self.assertEqual(m, x**2 * y)
        self.assertEqual(s.monomial_coefficient(m), 0)

    def test_s_polynomial_antisymmetry(self):
        x, y = self.R.gens()

        f = x**2 - y
        g = x * y - 1

        self.assertEqual(
            s_polynomial(f, g),
            -s_polynomial(g, f),
        )

        self.assertEqual(s_polynomial(f, f), 0)

    def test_nonmonic_s_polynomial(self):
        x, y = self.R.gens()

        f = x**2 - y
        g = x * y - 1

        self.assertEqual(
            s_polynomial(3 * f, 5 * g),
            s_polynomial(f, g),
        )

    # 05. Buchberger's criterion

    def test_invalid_groebner_basis(self):
        x, y = self.R.gens()

        G = [x**2 - y, x * y - 1]

        s = s_polynomial(G[0], G[1])

        self.assertEqual(
            normal_form(s, G),
            x - y**2,
        )

        self.assertFalse(buchberger_criterion(G))

    def test_valid_groebner_basis(self):
        x, y = self.R.gens()

        G = [x - y, y**2 - 1]

        self.assertTrue(buchberger_criterion(G))

    def test_monomial_groebner_basis(self):
        x, y = self.R.gens()

        G = [
            x**3,
            x**2 * y,
            x * y**2,
            y**3,
        ]

        checks = 0

        for f, g in combinations(G, 2):
            self.assertEqual(
                normal_form(s_polynomial(f, g), G),
                0,
            )

            checks += 1

        self.assertEqual(checks, 6)
        self.assertTrue(buchberger_criterion(G))

    # 06. Buchberger's algorithm

    def test_buchberger_nonlinear_system(self):
        x, y = self.R.gens()

        F = [x**2 - y, x * y - 1]

        G = self.verify_buchberger(F)

        self.assertEqual(
            normal_form(y**3 - 1, G),
            0,
        )

    def test_buchberger_circle_system(self):
        R = self.R
        x, y = R.gens()

        F = [x**2 + y**2 - 1, x - y]

        G = self.verify_buchberger(F)

        self.assertEqual(
            R.ideal(G).dimension(),
            0,
        )

    def test_buchberger_positive_dimension(self):
        R = self.R
        x, y = R.gens()

        G = self.verify_buchberger([x * y, x**2])

        self.assertEqual(
            R.ideal(G).dimension(),
            1,
        )

    def test_buchberger_unit_ideal(self):
        R = self.R
        x, _ = R.gens()

        G = self.verify_buchberger([x, x - 1])

        self.assertIn(R(1), R.ideal(G))

    def test_buchberger_three_variables(self):
        R = PolynomialRing(
            QQ,
            names=("x", "y", "z"),
            order="lex",
        )

        x, y, z = R.gens()

        G = self.verify_buchberger(
            [
                x - y,
                y - z,
                z**2 - 1,
            ]
        )

        self.assertEqual(
            R.ideal(G).dimension(),
            0,
        )

    # 07. Reduced Groebner bases

    def test_reduced_basis(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2 - y, x * y - 1])

        G = list(I.groebner_basis())

        self.assertEqual(
            G,
            [x - y**2, y**3 - 1],
        )

        self.assertTrue(is_reduced(G))
        self.assertEqual(R.ideal(G), I)

    def test_redundant_basis(self):
        x, y = self.R.gens()

        G = [x - y**2, y**3 - 1]
        H = [*G, x * (x - y**2)]

        self.assertTrue(is_reduced(G))
        self.assertFalse(is_reduced(H))

    def test_reduced_basis_uniqueness(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2 - y, x * y - 1])

        J = R.ideal(
            [
                5 * (x * y - 1),
                3 * (x**2 - y),
            ]
        )

        G = list(I.groebner_basis())

        self.assertEqual(
            G,
            list(J.groebner_basis()),
        )

        self.assertEqual(
            G,
            list(R.ideal(G).groebner_basis()),
        )

    # 08. Ideal membership

    def test_membership_via_groebner_basis(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2 - y, x * y - 1])

        members = [
            x**2 - y,
            x * y - 1,
            x - y**2,
            y**3 - 1,
            x**3 - 1,
            x**4 - x,
            x**2 * y - x,
        ]

        nonmembers = [
            R(1),
            x,
            y,
            x + y,
            x - 1,
            y - 1,
        ]

        for f in members:
            self.assertIn(f, I)
            self.assertEqual(I.reduce(f), 0)

        for f in nonmembers:
            self.assertNotIn(f, I)
            self.assertNotEqual(I.reduce(f), 0)

    def test_monomial_normal_forms(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2 - y, x * y - 1])

        checks = 0

        for a in range(13):
            for b in range(13):
                expected = y ** ((2 * a + b) % 3)

                self.assertEqual(
                    I.reduce(x**a * y**b),
                    expected,
                )

                checks += 1

        self.assertEqual(checks, 169)

    def test_constructed_ideal_members(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2 - y, x * y - 1])

        G = list(I.groebner_basis())

        f = x**5 + x * y**4 + y**7 + 3

        self.assertEqual(I.reduce(f), 2 * y + 4)

        checks = 0

        for a in range(6):
            for b in range(6):
                g = x**a * y**b * G[0] + (x + y) ** (a + b) * G[1]

                self.assertIn(g, I)
                self.assertEqual(I.reduce(g), 0)

                checks += 1

        self.assertEqual(checks, 36)

    # 09. Finite fields

    def test_prime_field_groebner_bases(self):
        for p in [2, 3, 5, 17, 101]:
            with self.subTest(characteristic=p):
                R = PolynomialRing(
                    GF(p),
                    names=("u", "v"),
                    order="lex",
                )

                u, v = R.gens()

                I = R.ideal([u**2 - v, u * v - 1])

                G = list(I.groebner_basis())

                self.assertEqual(
                    G,
                    [u - v**2, v**3 - 1],
                )

                self.assertEqual(I.dimension(), 0)
                self.assertTrue(is_reduced(G))

                self.assertEqual(I.reduce(u**3 - 1), 0)
                self.assertEqual(I.reduce(u**2), v)
                self.assertEqual(I.reduce(u), v**2)

                self.verify_buchberger([u**2 - v, u * v - 1])

    def test_extension_field_groebner_bases(self):
        fields = [
            (2, 8),
            (3, 4),
            (5, 4),
            (7, 2),
        ]

        for p, n in fields:
            with self.subTest(p=p, n=n):
                K = GF(p**n, "a")
                a = K.gen()

                R = PolynomialRing(
                    K,
                    names=("u", "v"),
                    order="lex",
                )

                u, v = R.gens()

                I = R.ideal(
                    [
                        u - a * v,
                        v**2 - 1,
                    ]
                )

                G = list(I.groebner_basis())

                self.assertEqual(
                    G,
                    [u - a * v, v**2 - 1],
                )

                self.assertEqual(I.dimension(), 0)
                self.assertEqual(I.reduce(u**2), a**2)

    def test_positive_characteristic_radical(self):
        for p in [2, 3, 5, 17]:
            with self.subTest(characteristic=p):
                R = PolynomialRing(
                    GF(p),
                    names=("u", "v"),
                    order="lex",
                )

                u, v = R.gens()

                I = R.ideal(
                    [
                        u - v,
                        v**p - 1,
                    ]
                )

                J = R.ideal(
                    [
                        u - v,
                        v - 1,
                    ]
                )

                self.assertEqual(I.radical(), J)
                self.assertNotEqual(I, J)

    def test_boolean_groebner_basis(self):
        R = PolynomialRing(
            GF(2),
            names=("x", "y", "z"),
            order="lex",
        )

        x, y, z = R.gens()

        I = R.ideal(
            [
                x**2 - x,
                y**2 - y,
                z**2 - z,
                x + y + z - 1,
            ]
        )

        self.assertEqual(
            list(I.groebner_basis()),
            [x + y + z + 1, y**2 + y, z**2 + z],
        )

        self.assertEqual(I.dimension(), 0)

    # 10. Polynomial system solving

    def test_rational_and_algebraic_solutions(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal([x**2 - y, x * y - 1])

        rational = I.variety(ring=QQ)
        algebraic = I.variety(ring=QQbar)

        self.assertEqual(len(rational), 1)
        self.assertEqual(len(algebraic), 3)

        self.assertEqual(
            (rational[0][x], rational[0][y]),
            (1, 1),
        )

        for point in algebraic:
            a = point[x]
            b = point[y]

            self.assertEqual(a**2 - b, 0)
            self.assertEqual(a * b - 1, 0)

    def test_circle_intersection_solutions(self):
        R = self.R
        x, y = R.gens()

        I = R.ideal(
            [
                x**2 + y**2 - 1,
                x - y,
            ]
        )

        points = I.variety(ring=QQbar)

        self.assertEqual(len(points), 2)

        for point in points:
            a = point[x]
            b = point[y]

            self.assertEqual(a, b)
            self.assertEqual(a**2 + b**2, 1)

    def test_inconsistent_polynomial_system(self):
        R = self.R
        x, _ = R.gens()

        I = R.ideal([x - 1, x - 2])

        self.assertEqual(
            list(I.groebner_basis()),
            [R(1)],
        )

        self.assertIn(R(1), I)

    def test_finite_field_system_solving(self):
        checks = 0

        for p in [2, 3, 5, 7, 17, 101]:
            with self.subTest(characteristic=p):
                K = GF(p)

                R = PolynomialRing(
                    K,
                    names=("u", "v"),
                    order="lex",
                )

                u, v = R.gens()

                I = R.ideal([u**2 - v, u * v - 1])

                actual = {(point[u], point[v]) for point in I.variety(ring=K)}

                expected = set()

                for a, b in product(K, repeat=2):
                    if a**2 == b and a * b == 1:
                        expected.add((a, b))

                    checks += 1

                self.assertEqual(actual, expected)

        self.assertEqual(checks, 10577)

    def test_boolean_system_solving(self):
        K = GF(2)

        R = PolynomialRing(
            K,
            names=("x", "y", "z"),
            order="lex",
        )

        x, y, z = R.gens()

        I = R.ideal(
            [
                x**2 - x,
                y**2 - y,
                z**2 - z,
                x + y + z - 1,
            ]
        )

        actual = {(point[x], point[y], point[z]) for point in I.variety(ring=K)}

        expected = {(a, b, c) for a, b, c in product(K, repeat=3) if a + b + c == 1}

        self.assertEqual(actual, expected)
        self.assertEqual(len(actual), 4)


if __name__ == "__main__":
    unittest.main()
