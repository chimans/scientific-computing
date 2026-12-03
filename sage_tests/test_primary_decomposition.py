"""Permanent validation of primary ideal decompositions."""

import unittest

from sage.all import GF, QQ, PolynomialRing

CHARACTERISTICS = (0, 2, 3, 5, 7, 17, 101)


def polynomial_ring(characteristic):
    """Construct an exact polynomial ring over a selected field."""
    field = QQ if characteristic == 0 else GF(characteristic)

    return PolynomialRing(
        field,
        names=("x", "y", "z"),
        order="lex",
    )


def intersect_ideals(ring, ideals):
    """Compute the intersection of a finite collection of ideals."""
    result = ring.ideal(1)

    for ideal in ideals:
        result = result.intersection(ideal)

    return result


class TestPrimaryDecomposition(unittest.TestCase):
    """Validate primary decompositions over exact coefficient fields."""

    def assert_primary_decomposition(
        self,
        ring,
        ideal,
        expected_components,
        expected_primes,
    ):
        """Validate decomposition invariants and mathematical oracles."""
        components = list(ideal.primary_decomposition())

        self.assertEqual(
            len(components),
            len(expected_components),
        )

        self.assertEqual(
            intersect_ideals(ring, components),
            ideal,
        )

        self.assertEqual(
            intersect_ideals(ring, expected_components),
            ideal,
        )

        for component in components:
            self.assertNotEqual(component, ring.ideal(1))
            self.assertTrue(component.is_primary())
            self.assertTrue(component.radical().is_prime())

            for generator in ideal.gens():
                self.assertIn(generator, component)

        for component in expected_components:
            self.assertTrue(component.is_primary())

        actual_primes = [component.radical() for component in components]

        self.assertEqual(
            len(actual_primes),
            len(expected_primes),
        )

        for expected in expected_primes:
            matches = [prime for prime in actual_primes if prime == expected]

            self.assertEqual(len(matches), 1)

    def test_prime_line(self):
        """A prime ideal is its own primary component."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, _y, _z = ring.gens()

                ideal = ring.ideal(x)

                self.assert_primary_decomposition(
                    ring,
                    ideal,
                    [ideal],
                    [ideal],
                )

    def test_triple_line(self):
        """A triple line is primary with a reduced line as radical."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, _y, _z = ring.gens()

                ideal = ring.ideal(x**3)

                self.assert_primary_decomposition(
                    ring,
                    ideal,
                    [ideal],
                    [ring.ideal(x)],
                )

    def test_two_lines(self):
        """Two distinct coordinate lines have two prime components."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()

                ideal = ring.ideal(x * y)

                self.assert_primary_decomposition(
                    ring,
                    ideal,
                    [ring.ideal(x), ring.ideal(y)],
                    [ring.ideal(x), ring.ideal(y)],
                )

    def test_repeated_components(self):
        """Repeated coordinate components retain distinct radicals."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()

                ideal = ring.ideal(x**2 * y**3)

                self.assert_primary_decomposition(
                    ring,
                    ideal,
                    [ring.ideal(x**2), ring.ideal(y**3)],
                    [ring.ideal(x), ring.ideal(y)],
                )

    def test_primary_point(self):
        """A non-reduced projective point has one primary component."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()

                ideal = ring.ideal(x**2, y**3)

                self.assert_primary_decomposition(
                    ring,
                    ideal,
                    [ideal],
                    [ring.ideal(x, y)],
                )

    def test_embedded_point(self):
        """A line can contain an embedded associated point."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()

                ideal = ring.ideal(x**2, x * y)

                self.assert_primary_decomposition(
                    ring,
                    ideal,
                    [
                        ring.ideal(x),
                        ring.ideal(x**2, y),
                    ],
                    [
                        ring.ideal(x),
                        ring.ideal(x, y),
                    ],
                )

    def test_embedded_origin(self):
        """The affine cone can contain an embedded origin."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, z = ring.gens()

                ideal = ring.ideal(x**2, x * y, x * z)

                self.assert_primary_decomposition(
                    ring,
                    ideal,
                    [
                        ring.ideal(x),
                        ring.ideal(x**2, y, z),
                    ],
                    [
                        ring.ideal(x),
                        ring.ideal(x, y, z),
                    ],
                )

    def test_mixed_dimension(self):
        """Minimal components can have different dimensions."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, z = ring.gens()

                ideal = ring.ideal(x * y, x * z)

                self.assert_primary_decomposition(
                    ring,
                    ideal,
                    [
                        ring.ideal(x),
                        ring.ideal(y, z),
                    ],
                    [
                        ring.ideal(x),
                        ring.ideal(y, z),
                    ],
                )


class TestAssociatedAndMinimalPrimes(unittest.TestCase):
    """Validate associated and minimal prime ideals."""

    def assert_same_ideal_collection(self, actual, expected):
        """Compare unordered collections using exact ideal equality."""
        self.assertEqual(len(actual), len(expected))

        for ideal in expected:
            self.assertEqual(
                sum(candidate == ideal for candidate in actual),
                1,
            )

    def assert_prime_classification(
        self,
        ideal,
        expected_associated,
        expected_minimal,
    ):
        """Validate prime classification and inclusion invariants."""
        associated = list(ideal.associated_primes())
        minimal = list(ideal.minimal_associated_primes())

        self.assert_same_ideal_collection(
            associated,
            expected_associated,
        )

        self.assert_same_ideal_collection(
            minimal,
            expected_minimal,
        )

        for prime in associated:
            self.assertTrue(prime.is_prime())

            for generator in ideal.gens():
                self.assertIn(generator, prime)

        derived_minimal = [
            prime
            for prime in associated
            if not any(
                other != prime and all(g in prime for g in other.gens())
                for other in associated
            )
        ]

        self.assert_same_ideal_collection(
            derived_minimal,
            minimal,
        )

        for prime in associated:
            self.assertTrue(
                any(all(g in prime for g in candidate.gens()) for candidate in minimal)
            )

        decomposition_radicals = [
            component.radical() for component in ideal.primary_decomposition()
        ]

        self.assert_same_ideal_collection(
            decomposition_radicals,
            associated,
        )

        self.assertEqual(
            intersect_ideals(ideal.ring(), minimal),
            ideal.radical(),
        )

    def test_prime_line_associated_primes(self):
        """A prime line has one associated and minimal prime."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, _y, _z = ring.gens()
                prime = ring.ideal(x)

                self.assert_prime_classification(prime, [prime], [prime])

    def test_triple_line_associated_primes(self):
        """Multiplicity does not change the unique associated prime."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, _y, _z = ring.gens()
                prime = ring.ideal(x)

                self.assert_prime_classification(ring.ideal(x**3), [prime], [prime])

    def test_two_lines_minimal_primes(self):
        """Distinct coordinate lines define incomparable primes."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()
                primes = [ring.ideal(x), ring.ideal(y)]

                self.assert_prime_classification(ring.ideal(x * y), primes, primes)

    def test_repeated_components_minimal_primes(self):
        """Repeated components retain the same minimal primes."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()
                primes = [ring.ideal(x), ring.ideal(y)]

                self.assert_prime_classification(
                    ring.ideal(x**2 * y**3), primes, primes
                )

    def test_primary_point_associated_primes(self):
        """A primary point has a unique associated prime."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()
                prime = ring.ideal(x, y)

                self.assert_prime_classification(
                    ring.ideal(x**2, y**3), [prime], [prime]
                )

    def test_embedded_point_prime_classification(self):
        """An embedded point is associated but not minimal."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()

                minimal = ring.ideal(x)
                embedded = ring.ideal(x, y)

                self.assert_prime_classification(
                    ring.ideal(x**2, x * y),
                    [minimal, embedded],
                    [minimal],
                )

    def test_embedded_origin_prime_classification(self):
        """The irrelevant ideal can be an embedded affine prime."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, z = ring.gens()

                minimal = ring.ideal(x)
                embedded = ring.ideal(x, y, z)

                self.assert_prime_classification(
                    ring.ideal(x**2, x * y, x * z),
                    [minimal, embedded],
                    [minimal],
                )

    def test_mixed_dimension_minimal_primes(self):
        """Minimal primes need not have equal dimensions."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, z = ring.gens()

                primes = [ring.ideal(x), ring.ideal(y, z)]

                self.assert_prime_classification(
                    ring.ideal(x * y, x * z),
                    primes,
                    primes,
                )

                self.assertEqual(
                    sorted(prime.dimension() for prime in primes),
                    [1, 2],
                )


class TestEmbeddedComponents(unittest.TestCase):
    """Validate embedded components through algebraic witnesses."""

    def test_embedded_point_annihilator(self):
        """The annihilator of x modulo I is the embedded point."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()

                ideal = ring.ideal(x**2, x * y)
                annihilator = ideal.quotient(ring.ideal(x))

                self.assertNotIn(x, ideal)
                self.assertEqual(annihilator, ring.ideal(x, y))
                self.assertTrue(annihilator.is_prime())
                self.assertIn(annihilator, ideal.associated_primes())
                self.assertNotIn(
                    annihilator,
                    ideal.minimal_associated_primes(),
                )

    def test_embedded_origin_annihilator(self):
        """The irrelevant ideal annihilates a nonzero class."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, z = ring.gens()

                ideal = ring.ideal(x**2, x * y, x * z)
                annihilator = ideal.quotient(ring.ideal(x))

                self.assertNotIn(x, ideal)
                self.assertEqual(annihilator, ring.ideal(x, y, z))
                self.assertTrue(annihilator.is_prime())
                self.assertIn(annihilator, ideal.associated_primes())
                self.assertNotIn(
                    annihilator,
                    ideal.minimal_associated_primes(),
                )

    def test_minimal_prime_annihilator(self):
        """A different nonzero class witnesses the minimal prime."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()

                ideal = ring.ideal(x**2, x * y)
                annihilator = ideal.quotient(ring.ideal(y))

                self.assertNotIn(y, ideal)
                self.assertEqual(annihilator, ring.ideal(x))
                self.assertIn(
                    annihilator,
                    ideal.minimal_associated_primes(),
                )

    def test_embedded_nilpotent_witness(self):
        """The embedded structure contains a nonzero nilpotent."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()

                ideal = ring.ideal(x**2, x * y)
                quotient = ring.quotient(ideal)
                witness = quotient(x)

                self.assertNotEqual(witness, quotient(0))
                self.assertEqual(witness**2, quotient(0))

    def test_embedded_zero_divisor_witness(self):
        """Two nonzero quotient classes have zero product."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()

                ideal = ring.ideal(x**2, x * y)
                quotient = ring.quotient(ideal)

                a = quotient(x)
                b = quotient(y)

                self.assertNotEqual(a, quotient(0))
                self.assertNotEqual(b, quotient(0))
                self.assertEqual(a * b, quotient(0))

                self.assertNotEqual(b**2, quotient(0))
                self.assertNotEqual(b**3, quotient(0))

    def test_embedded_radical_comparison(self):
        """Radicalization removes the embedded scheme structure."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, _z = ring.gens()

                ideal = ring.ideal(x**2, x * y)
                radical = ideal.radical()

                self.assertEqual(radical, ring.ideal(x))
                self.assertNotEqual(ideal, radical)

                self.assertEqual(len(ideal.associated_primes()), 2)
                self.assertEqual(len(radical.associated_primes()), 1)
                self.assertEqual(ideal.dimension(), radical.dimension())

    def test_embedded_origin_saturation(self):
        """Irrelevant saturation removes the embedded affine origin."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, z = ring.gens()

                ideal = ring.ideal(x**2, x * y, x * z)
                irrelevant = ring.ideal(x, y, z)

                saturated, exponent = ideal.saturation(irrelevant)

                self.assertEqual(saturated, ring.ideal(x))
                self.assertEqual(exponent, 1)
                self.assertNotEqual(saturated, ideal)

                self.assertEqual(saturated.radical(), ideal.radical())

                self.assertEqual(len(saturated.associated_primes()), 1)

    def test_embedded_point_saturation(self):
        """Saturation distinguishes a projective point from the origin."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                ring = polynomial_ring(characteristic)
                x, y, z = ring.gens()

                ideal = ring.ideal(x**2, x * y)
                irrelevant = ring.ideal(x, y, z)

                projective_saturation, _ = ideal.saturation(irrelevant)

                self.assertEqual(projective_saturation, ideal)

                saturated, exponent = ideal.saturation(ring.ideal(y))

                self.assertEqual(saturated, ring.ideal(x))
                self.assertEqual(exponent, 1)
                self.assertNotEqual(saturated, ideal)

                self.assertEqual(len(saturated.associated_primes()), 1)


def minimal_monomial_generators(exponents):
    """Remove redundant monomials using exponent divisibility."""
    unique = set(exponents)

    return sorted(
        exponent
        for exponent in unique
        if not any(
            other != exponent
            and all(a <= b for a, b in zip(other, exponent, strict=True))
            for other in unique
        )
    )


def monomial_intersection(left, right):
    """Compute monomial ideal intersection using exponent LCMs."""
    candidates = [
        tuple(max(a, b) for a, b in zip(first, second, strict=True))
        for first in left
        for second in right
    ]

    return minimal_monomial_generators(candidates)


class TestExactIdealReconstruction(unittest.TestCase):
    """Verify exact reconstruction with independent monomial arithmetic."""

    def verify_reconstruction(self, characteristic, generators, components):
        """Compare native and independently reconstructed ideals."""
        ring = polynomial_ring(characteristic)

        def make_ideal(exponents):
            return ring.ideal([ring.monomial(*exponent) for exponent in exponents])

        original = make_ideal(generators)

        expected_components = [make_ideal(component) for component in components]

        # Reconstruct using native ideal intersections.
        native = expected_components[0]

        for component in expected_components[1:]:
            native = native.intersection(component)

        self.assertEqual(native, original)

        # Reconstruct using independent exponent arithmetic.
        independent = minimal_monomial_generators(components[0])

        for component in components[1:]:
            independent = monomial_intersection(independent, component)

        self.assertEqual(
            independent,
            minimal_monomial_generators(generators),
        )

        self.assertEqual(make_ideal(independent), original)

        # Reconstruct from the computed primary decomposition.
        computed = list(original.primary_decomposition())

        self.assertTrue(computed)

        reconstructed = computed[0]

        for component in computed[1:]:
            reconstructed = reconstructed.intersection(component)

        self.assertEqual(reconstructed, original)

        # Verify exact containment in every computed component.
        for component in computed:
            for generator in original.gens():
                self.assertIn(generator, component)

        # Verify equality through canonical Groebner bases.
        self.assertEqual(
            list(reconstructed.groebner_basis()),
            list(original.groebner_basis()),
        )

    def test_reconstruct_prime_line(self):
        """Reconstruct a single prime line."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_reconstruction(
                    characteristic,
                    [(1, 0, 0)],
                    [[(1, 0, 0)]],
                )

    def test_reconstruct_triple_line(self):
        """Preserve the multiplicity of a triple line."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_reconstruction(
                    characteristic,
                    [(3, 0, 0)],
                    [[(3, 0, 0)]],
                )

    def test_reconstruct_two_lines(self):
        """Intersect two distinct coordinate prime ideals."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_reconstruction(
                    characteristic,
                    [(1, 1, 0)],
                    [[(1, 0, 0)], [(0, 1, 0)]],
                )

    def test_reconstruct_repeated_components(self):
        """Preserve distinct component multiplicities."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_reconstruction(
                    characteristic,
                    [(2, 3, 0)],
                    [[(2, 0, 0)], [(0, 3, 0)]],
                )

    def test_reconstruct_primary_point(self):
        """Preserve the non-reduced point ideal."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_reconstruction(
                    characteristic,
                    [(2, 0, 0), (0, 2, 0)],
                    [[(2, 0, 0), (0, 2, 0)]],
                )

    def test_reconstruct_embedded_point(self):
        """Reconstruct an ideal with an embedded point."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_reconstruction(
                    characteristic,
                    [(2, 0, 0), (1, 1, 0)],
                    [
                        [(1, 0, 0)],
                        [(2, 0, 0), (0, 1, 0)],
                    ],
                )

    def test_reconstruct_embedded_origin(self):
        """Reconstruct an ideal with an embedded affine origin."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_reconstruction(
                    characteristic,
                    [(2, 0, 0), (1, 1, 0), (1, 0, 1)],
                    [
                        [(1, 0, 0)],
                        [(2, 0, 0), (0, 1, 0), (0, 0, 1)],
                    ],
                )

    def test_reconstruct_mixed_dimensions(self):
        """Reconstruct components of different dimensions."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_reconstruction(
                    characteristic,
                    [(1, 1, 0), (1, 0, 1)],
                    [
                        [(1, 0, 0)],
                        [(0, 1, 0), (0, 0, 1)],
                    ],
                )


class TestPrimaryComponentValidation(unittest.TestCase):
    """Validate primary components and irredundant decompositions."""

    def verify_components(
        self,
        characteristic,
        generators,
        expected_radicals,
    ):
        """Verify primary components and strict reconstruction."""
        ring = polynomial_ring(characteristic)

        def make_ideal(exponents):
            return ring.ideal([ring.monomial(*exponent) for exponent in exponents])

        original = make_ideal(generators)
        unit = ring.ideal(1)

        components = list(original.primary_decomposition())

        self.assertTrue(components)

        self.assertEqual(
            len(components),
            len(expected_radicals),
        )

        radicals = [component.radical() for component in components]

        expected = [make_ideal(exponents) for exponents in expected_radicals]

        # Every component must be a proper primary ideal.
        for component, radical in zip(components, radicals, strict=True):
            self.assertNotEqual(component, unit)
            self.assertTrue(component.is_primary())
            self.assertTrue(radical.is_prime())

            self.assertEqual(
                radical.radical(),
                radical,
            )

            for generator in original.gens():
                self.assertIn(generator, component)

            for generator in component.gens():
                self.assertIn(generator, radical)

        # The radical ideals must be distinct.
        for i, radical in enumerate(radicals):
            for other in radicals[i + 1 :]:
                self.assertNotEqual(radical, other)

        # Compare associated radicals with mathematical expectations.
        for expected_radical in expected:
            matches = [radical for radical in radicals if radical == expected_radical]

            self.assertEqual(len(matches), 1)

        # Reconstruct the original ideal.
        reconstructed = unit

        for component in components:
            reconstructed = reconstructed.intersection(component)

        self.assertEqual(reconstructed, original)

        # Removing any component must enlarge the intersection.
        for index, removed in enumerate(components):
            remaining = unit

            for j, component in enumerate(components):
                if j != index:
                    remaining = remaining.intersection(component)

            self.assertNotEqual(remaining, original)

            for generator in original.gens():
                self.assertIn(generator, remaining)

            # A Groebner basis element provides an exact witness.
            witnesses = [
                generator
                for generator in remaining.groebner_basis()
                if generator not in original
            ]

            self.assertTrue(witnesses)

            witness = witnesses[0]

            self.assertNotIn(witness, removed)

            for j, component in enumerate(components):
                if j != index:
                    self.assertIn(witness, component)

    def test_validate_prime_line(self):
        """Validate a single prime component."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_components(
                    characteristic,
                    [(1, 0, 0)],
                    [[(1, 0, 0)]],
                )

    def test_validate_triple_line(self):
        """Validate a non-reduced primary line."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_components(
                    characteristic,
                    [(3, 0, 0)],
                    [[(1, 0, 0)]],
                )

    def test_validate_two_lines(self):
        """Verify that neither prime component is redundant."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_components(
                    characteristic,
                    [(1, 1, 0)],
                    [
                        [(1, 0, 0)],
                        [(0, 1, 0)],
                    ],
                )

    def test_validate_repeated_components(self):
        """Validate primary components with distinct radicals."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_components(
                    characteristic,
                    [(2, 3, 0)],
                    [
                        [(1, 0, 0)],
                        [(0, 1, 0)],
                    ],
                )

    def test_validate_primary_point(self):
        """Validate a non-reduced primary point."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_components(
                    characteristic,
                    [(2, 0, 0), (0, 2, 0)],
                    [[(1, 0, 0), (0, 1, 0)]],
                )

    def test_validate_embedded_point(self):
        """Verify that the embedded point is necessary."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_components(
                    characteristic,
                    [(2, 0, 0), (1, 1, 0)],
                    [
                        [(1, 0, 0)],
                        [(1, 0, 0), (0, 1, 0)],
                    ],
                )

    def test_validate_embedded_origin(self):
        """Verify that the embedded affine origin is necessary."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_components(
                    characteristic,
                    [(2, 0, 0), (1, 1, 0), (1, 0, 1)],
                    [
                        [(1, 0, 0)],
                        [
                            (1, 0, 0),
                            (0, 1, 0),
                            (0, 0, 1),
                        ],
                    ],
                )

    def test_validate_mixed_dimensions(self):
        """Validate necessary components of different dimensions."""
        for characteristic in CHARACTERISTICS:
            with self.subTest(characteristic=characteristic):
                self.verify_components(
                    characteristic,
                    [(1, 1, 0), (1, 0, 1)],
                    [
                        [(1, 0, 0)],
                        [(0, 1, 0), (0, 0, 1)],
                    ],
                )


if __name__ == "__main__":
    unittest.main()
