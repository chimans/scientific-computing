# Mathematical Test Coverage

## 1. Overview

This document describes the mathematical validation
architecture of the Scientific Computing Laboratory.

The objective is to establish reproducible computational
validation through exact arithmetic, numerical accuracy
checks, algebraic identities, exhaustive enumeration,
and cross-engine comparisons.

The current validation checkpoint was recorded on
2026-12-03.

## 2. Validation Summary

| Metric | Value |
|---|---:|
| Permanent Python tests | 1231 |
| Permanent SageMath tests | 314 |
| Total permanent tests | 1545 |
| Passing tests | 1545 |
| Failed tests in recorded regression | 0 |
| Python test modules | 8 |
| SageMath test modules | 9 |
| Total test modules | 15 |
| Compatible Python packages | 48 |
| Permanent benchmark scripts | 1 |

All 1545 collected test cases passed in the recorded
regression run.

This is a test pass rate of 100 percent, not a
measurement of source-code coverage or a proof of
mathematical completeness.

## 3. Mathematical Domain Coverage

| Mathematical domain | Test cases |
|---|---:|
| Numerical linear algebra | 15 |
| Symbolic mathematics | 20 |
| Abstract algebra and group theory | 25 |
| Computational number theory | 25 |
| Finite fields | 40 |
| Computational algebraic geometry | 1420 |
| Total | 1545 |

Algebraic geometry represents approximately 91.9
percent of the currently collected test cases.

The distribution reflects the current development
focus rather than the relative importance of the
mathematical disciplines.

## 4. Python Test Inventory

The Python environment uses pytest for test collection,
parameterization, execution, and regression reporting.

| Test module | Tests |
|---|---:|
| [test_algebraic_geometry.py](../tests/test_algebraic_geometry.py) | 135 |
| [test_finite_fields.py](../tests/test_finite_fields.py) | 15 |
| [test_number_theory.py](../tests/test_number_theory.py) | 25 |
| [test_numerical_linear_algebra.py](../tests/test_numerical_linear_algebra.py) | 15 |
| [test_symbolic_mathematics.py](../tests/test_symbolic_mathematics.py) | 20 |
| [test_projective_cross_engine.py](../tests/test_projective_cross_engine.py) | 664 |
| [test_reduced_structure_cross_engine.py](../tests/test_reduced_structure_cross_engine.py) | 266 |
| [test_characteristic_multiplicity.py](../tests/test_characteristic_multiplicity.py) | 91 |
| Total | 1231 |

## 5. SageMath Test Inventory

SageMath tests use the standard Python unittest
framework within the SageMath runtime.

| Test module | Tests |
|---|---:|
| [test_abstract_algebra.py](../sage_tests/test_abstract_algebra.py) | 25 |
| [test_affine_varieties.py](../sage_tests/test_affine_varieties.py) | 30 |
| [test_finite_fields.py](../sage_tests/test_finite_fields.py) | 25 |
| [test_groebner_bases.py](../sage_tests/test_groebner_bases.py) | 35 |
| [test_ideal_operations.py](../sage_tests/test_ideal_operations.py) | 30 |
| [test_multivariate_polynomials.py](../sage_tests/test_multivariate_polynomials.py) | 25 |
| [test_projective_algebraic_sets.py](../sage_tests/test_projective_algebraic_sets.py) | 80 |
| [test_projective_varieties.py](../sage_tests/test_projective_varieties.py) | 24 |
| [test_primary_decomposition.py](../sage_tests/test_primary_decomposition.py) | 40 |
| Total | 314 |

## 6. Numerical Linear Algebra

Test count: 15.

Computational engines:

- NumPy
- SciPy
- Native numerical linear algebra backends

Validated mathematical operations include:

- Matrix arithmetic
- Determinants and inverses
- Eigenvalues and eigenvectors
- LU decomposition
- QR decomposition
- Cholesky decomposition
- Singular value decomposition
- Linear system solving
- Sparse matrix computation
- Matrix conditioning
- Numerical sensitivity
- Krylov subspace construction
- Conjugate gradient methods
- GMRES

Numerical validation uses approximate equality
and appropriate floating-point tolerances.

The reference tolerances used in the numerical
linear algebra suite are

$$
\mathrm{rtol}=10^{-10},
\qquad
\mathrm{atol}=10^{-12}.
$$

For scalar comparisons, a common tolerance condition is

$$
|a-b|
\leq
\mathrm{atol}+\mathrm{rtol}|b|.
$$

Numerical tests must not be interpreted as exact
symbolic proofs.

## 7. Symbolic Mathematics

Test count: 20.

Primary computational engine: SymPy.

Validated operations include:

- Exact rational arithmetic
- Arbitrary-precision integers
- Symbolic simplification
- Polynomial expansion and factorization
- Polynomial division
- Polynomial greatest common divisors
- Exact roots and equation solving
- Symbolic differentiation
- Symbolic integration
- Limits
- Taylor expansions
- Exact matrix arithmetic
- Symbolic eigenvalues
- Ordinary differential equations

Symbolic validation uses exact mathematical values
where supported by the coefficient domain.

## 8. Abstract Algebra and Group Theory

Test count: 25.

Primary computational environment: SageMath.

Validated mathematical structures include:

- Cyclic groups
- Symmetric groups
- Alternating groups
- Dihedral groups
- Subgroups and normal subgroups
- Quotient groups
- Group homomorphisms
- Group isomorphisms
- Group actions
- Sylow subgroups
- Modular rings
- Polynomial quotient rings

Representative mathematical identities include
Lagrange's theorem:

$$
|G|=[G:H]|H|.
$$

The orbit-stabilizer theorem:

$$
|G|=|\operatorname{Orb}(x)|
|\operatorname{Stab}(x)|.
$$

And the first isomorphism theorem:

$$
G/\ker(\varphi)
\cong
\operatorname{im}(\varphi).
$$

These identities are computationally verified for
selected finite algebraic structures.

## 9. Computational Number Theory

Test count: 25.

Computational engines include:

- Native Python
- GMPY2
- SymPy
- FLINT
- PARI/GP

Validated operations include:

- Greatest common divisors
- Bezout identities
- Least common multiples
- Modular arithmetic
- Modular inverses
- Modular exponentiation
- Primality testing
- Integer factorization
- Euler's totient function
- Chinese remainder theorem
- Fermat's little theorem
- Euler's theorem
- Primitive roots
- Multiplicative orders
- Legendre and Jacobi symbols
- Quadratic residues
- Integer square roots
- Continued fractions
- Diophantine equations

Representative exact identities include

$$
ax+by=\gcd(a,b)
$$

and, for coprime a and n,

$$
a^{\varphi(n)}\equiv1\pmod n.
$$

Cross-library comparisons provide additional
validation for selected arithmetic operations.

## 10. Finite Fields

Total test count: 40.

| Environment | Tests |
|---|---:|
| Python | 15 |
| SageMath | 25 |

The finite field module validates arithmetic over
prime fields and extension fields.

Representative fields include

$$
\mathbb{F}_{17},
\mathbb{F}_{101},
\mathbb{F}_{257},
$$

and

$$
\mathbb{F}_{2^8},
\mathbb{F}_{3^4},
\mathbb{F}_{5^4},
\mathbb{F}_{7^2}.
$$

Validated properties include:

- Field addition and multiplication
- Additive and multiplicative identities
- Additive and multiplicative inverses
- Distributivity
- Irreducible polynomial construction
- Extension field arithmetic
- Frobenius automorphisms
- Fixed fields
- Field trace
- Field norm
- Independent AES finite field arithmetic

For a finite field with q elements,

$$
a^q=a
$$

for every field element a.

For nonzero elements,

$$
a^{q-1}=1.
$$

For the extension of degree m over a field with p
elements, the trace and norm are

$$
\operatorname{Tr}(a)
=
\sum_{i=0}^{m-1}a^{p^i},
$$

and

$$
\operatorname{N}(a)
=
\prod_{i=0}^{m-1}a^{p^i}.
$$

The earlier finite field validation milestone
included 218614 pair comparisons across selected
arithmetic engines and field configurations.

This count represents comparison operations,
not distinct field-element pairs or collected tests.

AES field arithmetic is included for mathematical
validation and is not an audited cryptographic
implementation.

## 11. Computational Algebraic Geometry

Total test count: 787.

| Component | Tests |
|---|---:|
| Multivariate polynomial rings | 25 |
| Ideal operations | 30 |
| Groebner bases | 35 |
| Affine varieties | 30 |
| Foundational projective geometry | 24 |
| Projective algebraic sets | 80 |
| SymPy and cross-engine validation | 135 |
| Projective cross-engine infrastructure | 664 |
| Reduced structure cross-engine verification | 266 |
| Primary decomposition and embedded components | 40 |
| Characteristic-dependent multiplicity | 91 |
| Total | 1420 |

The Python algebraic geometry module contains:

| Validation category | Tests |
|---|---:|
| Symbolic polynomial and ideal operations | 15 |
| Cross-engine Groebner bases | 90 |
| Cross-engine affine point sets | 30 |
| Total | 135 |

The Groebner basis comparison matrix consists of
six polynomial systems, three monomial orderings,
and five coefficient fields.

The affine comparison matrix consists of six
polynomial systems over five prime fields.

Exact mathematical results are compared through
canonical representations and exact point sets.

Projective geometry coverage currently includes
projective space, homogeneous polynomials,
homogeneous ideals, and projective algebraic sets.

The permanent projective algebraic set module contains:

| Validation category | Tests |
|---|---:|
| Projective construction | 12 |
| Point membership | 8 |
| Defining ideals | 8 |
| Projective unions | 8 |
| Projective intersections | 8 |
| Empty sets and saturation | 12 |
| Radical and reduced structures | 12 |
| Finite-field projective validation | 12 |
| Total | 80 |

The finite-field projective test class contains
12 permanent test methods covering:

- Prime-field projective cardinality
- Extension-field projective cardinality
- Independent projective point enumeration
- Coordinate scaling invariance
- Projective line cardinality
- Exact conic parametrization
- Unions of two coordinate lines
- Unions of three coordinate lines
- Non-reduced point-set equivalence
- Characteristic-dependent intersections
- Finite-field projective vanishing equations
- Exhaustive large-field conic enumeration

The test class covers 16 distinct field sizes.

The GF(256) and GF(625) conic tests enumerate
457,044 projective points in total.

Subtests and individual point evaluations are
not counted as additional permanent tests.

The reference enumeration algorithm uses
SageMath finite-field arithmetic and does not
establish complete engine independence.

The suite includes exact ideal operations,
quotient ring identities, nilpotent elements,
saturation, and exhaustive point enumeration
over selected prime fields.

Equality of underlying point sets is distinguished
from equality of ideals and scheme structures.

Permanent finite-field projective tests and selected
cross-engine point-set, ideal-operation, radical,
quotient ring, and nilpotency comparisons are implemented.
Further projective and cross-engine validation remains
under development.

See [Computational Algebraic Geometry](algebraic_geometry.md)
for mathematical definitions, algorithms, detailed
validation scope, and research limitations.

## 12. Validation Methodology

### 12.1 Exact Mathematical Validation

Exact arithmetic is preferred when the mathematical
problem admits an exact representation.

Examples include integers, rational numbers,
finite field elements, polynomial coefficients,
and exact algebraic identities.

### 12.2 Numerical Validation

Floating-point computations use numerical
tolerances and appropriate reference values.

Numerical accuracy depends on the conditioning
of the problem, floating-point precision, and
the numerical algorithm.

### 12.3 Algebraic Identity Validation

Selected mathematical structures are validated
through defining identities, invariants, and
structural properties.

### 12.4 Exhaustive Enumeration

For computationally manageable finite structures,
the framework enumerates elements or coordinate
pairs to verify selected mathematical properties.

Exhaustive enumeration over a small finite field
does not establish correctness for arbitrary
field sizes.

### 12.5 Cross-engine Verification

Selected computations are independently evaluated
using multiple computational engines.

Agreement is checked through exact arithmetic,
canonical representations, mathematical identities,
or numerical tolerances as appropriate.

Cross-engine verification is not equivalent to
formal verification.

### 12.6 Regression Testing

Permanent tests are executed after changes to
the research environment.

Regression testing helps detect unintended
changes in previously validated computations.

## 13. Running the Test Suites

Execute all commands from the repository root.

### Python test collection

```bash
uv run --locked pytest tests --collect-only -q
```

### Python regression

```bash
uv run --locked pytest tests -q -W error
```

### SageMath regression

```bash
sage -python -m unittest discover -s sage_tests
```

### Detailed SageMath regression

```bash
sage -python -m unittest discover -s sage_tests -v
```

### Code quality

```bash
uv run --locked ruff check tests sage_tests benchmarks
```

### Dependency integrity

```bash
uv pip check
```

The Python and SageMath test directories are
executed separately because they depend on
different mathematical runtimes.

### Projective cross-engine test inventory

The dedicated projective cross-engine module contains twenty-one
test function definitions and 664 collected test cases.

| Validation category | Tests |
|---|---:|
| Canonical polynomial cross-engine comparisons | 252 |
| Canonical basis order independence | 1 |
| Canonical prime-field residues | 1 |
| Canonical rational coefficients | 1 |
| Canonical zero polynomial | 1 |
| Invalid characteristic rejection | 7 |
| Invalid projective coordinates | 8 |
| Projective normalization scaling | 7 |
| Projective zero-vector rejection | 7 |
| Projective space cardinality | 18 |
| Projective candidate normalization | 6 |
| Projective point-set cross-engine comparisons | 96 |
| Projective conic parametrization | 6 |
| Reduced projective point-set equality | 6 |
| Characteristic-dependent intersections | 6 |
| Exact rational projective points | 5 |
| Cross-engine ideal operations | 84 |
| Ideal operation commutativity | 84 |
| Projective union and intersection point sets | 54 |
| Non-reduced ideal distinctions | 7 |
| Zero and unit ideal identities | 7 |
| Total | 664 |

The canonical polynomial comparisons use independent
SymPy and SageMath execution environments.

The normalization and invalid-input tests validate
the shared projective testing infrastructure.

The 96 permanent projective point-set comparisons cover
16 homogeneous systems over six prime fields:
GF(2), GF(3), GF(5), GF(7), GF(17), and GF(101).

Additional tests validate projective cardinality,
candidate normalization, conic parametrization,
characteristic-dependent intersections, reduced point-set
equality, and exact rational projective points.

The additional 236 permanent test cases validate ideal
operations, commutativity, projective union and intersection
point sets, non-reduced ideal distinctions, and zero and
unit ideal identities.

The ideal-operation matrix contains 84 configurations
formed from 12 ideal pairs over seven coefficient fields.
The finite-field point-set matrix contains 54 configurations
formed from nine ideal pairs over six prime fields.

Exact ideal comparisons use canonical Groebner bases.
SymPy elimination-based intersections are compared with
native SageMath ideal intersections.

Point-set equality alone does not establish
scheme-theoretic equality or equality of defining ideals.

These tests do not establish complete projective
algebraic geometry coverage.

## 14. Recorded Regression Results

The recorded full regression produced:

| Validation | Result |
|---|---|
| Python regression | 1231 passed |
| SageMath regression | 314 passed |
| Ruff lint checks | Passed |
| Python dependency integrity | 48 compatible packages |
| Benchmark basis verification | Passed |

Representative execution times from the recorded
environment were:

| Test suite | Time |
|---|---:|
| Python regression | 27.85 seconds |
| SageMath regression | 6.893 seconds |

These times describe a specific local execution
and are not guaranteed performance targets.

## 15. Benchmark Separation

Performance benchmarks are maintained separately
from mathematical correctness tests.

The Groebner basis benchmark performs 60 measured
computations under the recorded configuration.

These computations are not included in the
1545-test regression count.

See [Benchmark Methodology](benchmark_methodology.md).

## 16. Coverage Limitations

The term test coverage in this document refers
to the mathematical topics and collected test
cases included in the validation framework.

No line-coverage or branch-coverage percentage
has been established.

A single collected test may contain multiple
assertions, subtests, loops, or exhaustive
enumeration operations.

Passing tests do not establish correctness for
all mathematical inputs.

The current laboratory does not provide:

- Formal verification of computer algebra systems
- Exhaustive validation over arbitrary fields
- General algorithm complexity guarantees
- Complete projective algebraic geometry coverage
- Audited production cryptographic implementations

Additional mathematical modules and automated
validation workflows remain under development.

## 17. Future Validation Modules

- Completion of projective algebraic geometry
- Dimension theory and coordinate rings
- Singularities and Jacobian criterion
- Elimination theory
- Elliptic curves
- Isogenies
- Lattices and LLL reduction
- Classical cryptography
- Expanded cross-library verification
- Automated regression workflows
- Reproducibility checks from clean clones

## Reduced Structure Test Inventory

The module contains five test function definitions
and 266 collected parameterized test cases.

| Validation category | Tests |
|---|---:|
| Radical ideal cross-engine comparisons | 84 |
| Nonmonomial input rejection | 7 |
| Redundant generator invariance | 7 |
| Reduced quotient ring cross-engine comparisons | 84 |
| Nilpotency cross-engine comparisons | 84 |
| Total | 266 |

The main validation matrix combines twelve ideal
structures with seven coefficient fields.

The suite validates:

- Exact monomial radical computation.
- Radical containment and idempotence.
- Reduced quotient ring classification.
- Integral domains and zero rings.
- Exact normal forms and quotient kernels.
- Quotient homomorphism identities.
- Explicit nonzero zero-divisor witnesses.
- Nilpotent element classification.
- Minimal positive nilpotency indices.
- Nilradical ideal powers and vanishing indices.

The zero element and zero ideal use the smallest
positive vanishing exponent convention.

The nilpotency power bound is eight for the selected
examples. Non-nilpotent classifications additionally
use exact radical membership.

The independent radical implementation is restricted
to monomial ideals. The suite does not establish
general primary decomposition, geometric reducedness,
or universal correctness of the computational engines.

Recorded targeted regression: 266 passed in 10.02 seconds.

## Primary Decomposition Test Inventory

The dedicated SageMath module contains five test
classes and 40 permanent unittest methods.

| Validation category | Methods | Configurations |
|---|---:|---:|
| Primary decomposition | 8 | 56 |
| Associated and minimal primes | 8 | 56 |
| Embedded components | 8 | 56 |
| Exact ideal reconstruction | 8 | 56 |
| Primary component validation | 8 | 56 |
| Total | 40 | 280 |

Coefficient fields: QQ and GF(p), where
p is 2, 3, 5, 7, 17, or 101.

The mathematical configurations are unittest subtests,
not additional collected test methods.

Recorded targeted regression: 40 tests passed
in 13.457 seconds.

Recorded full regression:

| Suite | Passing tests | Time (seconds) |
|---|---:|---:|
| Python | 1231 | 31.900 |
| SageMath | 314 | 20.115 |
| Total | 1545 | 52.015 |

All 24 source files checked by Ruff passed
the recorded formatting validation.

The algebraic geometry suite contains 1420 tests,
representing approximately 91.91 percent of the
total test inventory. This is a test distribution
metric, not a source-code coverage measurement.

The primary decomposition suite uses exact mathematical
oracles for selected structures and native SageMath
operations. It does not provide an independent general
primary decomposition engine.

## Characteristic Multiplicity Test Inventory

| Metric | Value |
|---|---:|
| Permanent parameterized tests | 91 |
| Coefficient fields | 7 |
| Polynomial exponents | 13 |
| Reduced configurations | 74 |
| Non-reduced configurations | 17 |
| Maximum nilradical index | 49 |
| Failed tests | 0 |

The module compares exact mathematical results
between SymPy and SageMath for the selected
polynomial family x^n - y^n.

Recorded targeted regression: 91 passed in 4.73 seconds.

### Current full regression

| Suite | Passing tests | Time (seconds) |
|---|---:|---:|
| Python | 1231 | 31.900 |
| SageMath | 314 | 20.115 |
| Total | 1545 | 52.015 |

All 24 source files passed Ruff formatting validation.

The algebraic geometry suite contains 1420 tests,
representing approximately 91.91 percent of the
total test inventory.

This percentage describes test distribution,
not source-code coverage.
