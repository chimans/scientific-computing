"""Exact algebraic verification using SageMath and GAP."""

import unittest
from itertools import product

from sage.all import (
    QQ,
    ZZ,
    AlternatingGroup,
    CyclicPermutationGroup,
    DihedralGroup,
    PolynomialRing,
    SymmetricGroup,
    Zmod,
)


class TestGroupTheory(unittest.TestCase):
    def test_closure(self):
        G = SymmetricGroup(3)
        elements = list(G)

        for a, b in product(elements, repeat=2):
            self.assertIn(a * b, G)

    def test_associativity(self):
        G = SymmetricGroup(3)

        for a, b, c in product(list(G), repeat=3):
            self.assertEqual((a * b) * c, a * (b * c))

    def test_identity(self):
        G = SymmetricGroup(4)
        e = G.one()

        for a in G:
            self.assertEqual(a * e, a)
            self.assertEqual(e * a, a)

    def test_inverse(self):
        G = SymmetricGroup(4)
        e = G.one()

        for a in G:
            self.assertEqual(a * a.inverse(), e)
            self.assertEqual(a.inverse() * a, e)

    def test_cyclic_group(self):
        G = CyclicPermutationGroup(12)
        g = G.gen(0)

        self.assertEqual(G.order(), 12)
        self.assertEqual(g.order(), 12)
        self.assertTrue(G.is_cyclic())
        self.assertTrue(G.is_abelian())

    def test_element_orders(self):
        G = CyclicPermutationGroup(12)
        g = G.gen(0)

        self.assertEqual((g**2).order(), 6)
        self.assertEqual((g**3).order(), 4)
        self.assertEqual((g**4).order(), 3)
        self.assertEqual((g**6).order(), 2)

    def test_abelian_group(self):
        G = CyclicPermutationGroup(12)

        for a, b in product(list(G), repeat=2):
            self.assertEqual(a * b, b * a)

    def test_symmetric_groups(self):
        for n in (3, 4, 5):
            G = SymmetricGroup(n)

            self.assertEqual(G.order(), ZZ(n).factorial())
            self.assertFalse(G.is_abelian())

    def test_alternating_groups(self):
        self.assertEqual(AlternatingGroup(4).order(), 12)
        self.assertEqual(AlternatingGroup(5).order(), 60)
        self.assertTrue(AlternatingGroup(5).is_simple())

    def test_dihedral_group(self):
        G = DihedralGroup(8)

        self.assertEqual(G.order(), 16)
        self.assertFalse(G.is_abelian())
        self.assertEqual(G.center().order(), 2)

    def test_dihedral_relations(self):
        G = DihedralGroup(8)
        r, s = G.gens()

        self.assertEqual(r.order(), 8)
        self.assertEqual(s.order(), 2)
        self.assertEqual(s * r * s, r.inverse())

    def test_lagrange_theorem(self):
        G = SymmetricGroup(4)

        for H in G.subgroups():
            self.assertEqual(G.order() % H.order(), 0)

    def test_normal_subgroup(self):
        G = SymmetricGroup(4)
        H = G.subgroup(AlternatingGroup(4).gens())

        self.assertEqual(H.order(), 12)
        self.assertTrue(H.is_normal(G))

    def test_quotient_group(self):
        G = SymmetricGroup(4)
        H = G.subgroup(AlternatingGroup(4).gens())
        Q = G.quotient(H)

        self.assertEqual(Q.order(), 2)
        self.assertTrue(Q.is_cyclic())

    def test_group_homomorphism(self):
        G = CyclicPermutationGroup(12)
        H = CyclicPermutationGroup(4)

        g = G.gen(0)
        h = H.gen(0)

        phi = G.hom([h], H)

        self.assertEqual(phi(g), h)
        self.assertEqual(phi.kernel().order(), 3)

        self.assertEqual(phi.image(G).order(), 4)

    def test_group_isomorphism(self):
        G = DihedralGroup(3)
        H = SymmetricGroup(3)

        self.assertTrue(G.is_isomorphic(H))

    def test_orbit_stabilizer(self):
        G = SymmetricGroup(4)

        orbit = G.orbit(1)
        stabilizer = G.stabilizer(1)

        self.assertEqual(len(orbit), 4)
        self.assertEqual(stabilizer.order(), 6)
        self.assertEqual(
            len(orbit) * stabilizer.order(),
            G.order(),
        )

    def test_sylow_subgroups(self):
        G = SymmetricGroup(4)

        P2 = G.sylow_subgroup(2)
        P3 = G.sylow_subgroup(3)

        self.assertEqual(P2.order(), 8)
        self.assertEqual(P3.order(), 3)


class TestRingTheory(unittest.TestCase):
    def test_ring_axioms(self):
        R = Zmod(6)
        elements = list(R)

        for a, b, c in product(elements, repeat=3):
            self.assertIn(a + b, R)
            self.assertIn(a * b, R)
            self.assertEqual(a + b, b + a)
            self.assertEqual((a + b) + c, a + (b + c))
            self.assertEqual((a * b) * c, a * (b * c))
            self.assertEqual(a * (b + c), a * b + a * c)
            self.assertEqual((a + b) * c, a * c + b * c)
            self.assertEqual(a + R.zero(), a)
            self.assertEqual(a + (-a), R.zero())
            self.assertEqual(a * R.one(), a)

    def test_ring_units(self):
        R = Zmod(12)

        units = {int(a) for a in R if a.is_unit()}

        self.assertEqual(units, {1, 5, 7, 11})

    def test_zero_divisors(self):
        R = Zmod(12)

        a = R(3)
        b = R(4)

        self.assertNotEqual(a, 0)
        self.assertNotEqual(b, 0)
        self.assertEqual(a * b, 0)
        self.assertFalse(R.is_integral_domain())

    def test_principal_ideal(self):
        R = PolynomialRing(QQ, "x")
        x = R.gen()

        I = R.ideal(x**2 - 1)

        self.assertIn(x**2 - 1, I)
        self.assertIn(x**3 - x, I)
        self.assertNotIn(x, I)

    def test_quotient_ring(self):
        R = PolynomialRing(QQ, "x")
        x = R.gen()

        Q = R.quotient(x**2 + 1, "a")
        a = Q.gen()

        self.assertEqual(a**2, -Q.one())
        self.assertEqual(a**4, Q.one())


class TestPolynomialRings(unittest.TestCase):
    def test_euclidean_division(self):
        R = PolynomialRing(QQ, "x")
        x = R.gen()

        f = x**4 - 1
        g = x - 1

        q, r = f.quo_rem(g)

        self.assertEqual(r, 0)
        self.assertEqual(q, x**3 + x**2 + x + 1)
        self.assertEqual(f, q * g + r)

    def test_polynomial_gcd(self):
        R = PolynomialRing(QQ, "x")
        x = R.gen()

        f = x**4 - 1
        g = x**3 - 1

        self.assertEqual(f.gcd(g), x - 1)


if __name__ == "__main__":
    unittest.main(verbosity=2)
