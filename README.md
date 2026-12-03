# Scientific Computing Laboratory

![Status](https://img.shields.io/badge/status-active_development-blue)
![Python](https://img.shields.io/badge/Python-3.12.16-blue)
![SageMath](https://img.shields.io/badge/SageMath-10.9-orange)
![Architecture](https://img.shields.io/badge/architecture-ARM64-lightgrey)
![Validation](https://img.shields.io/badge/recorded_tests-1545_passed-brightgreen)

A computational mathematics research laboratory focused on
exact algebra, numerical computation, algebraic geometry,
number theory, and mathematical foundations of cryptography.

The laboratory combines independent computational engines,
permanent mathematical tests, reproducible Python dependencies,
and documented computational experiments.

## Research Objectives

- Numerical linear algebra and Krylov subspace methods
- Symbolic and exact mathematical computation
- Computational abstract algebra and group theory
- Computational number theory
- Finite fields and Galois theory
- Computational algebraic geometry
- Elliptic curves and isogenies
- Lattice-based mathematical methods
- Mathematical foundations of cryptography

## Current Validation Milestone

| Mathematical domain | Tests |
|---|---:|
| Numerical Linear Algebra | 15 |
| Symbolic Mathematics | 20 |
| Abstract Algebra and Group Theory | 25 |
| Computational Number Theory | 25 |
| Finite Fields | 40 |
| Algebraic Geometry | 1420 |
| **Total** | **1545** |

### Test Execution Environments

| Runtime | Framework | Passing tests |
|---|---|---:|
| Python 3.12.16 | pytest | 1231 |
| SageMath 10.9 | unittest | 314 |
| **Total** | | **1545** |

These counts describe the recorded local validation
checkpoint, not a continuous integration result.

## Computational Algebraic Geometry

The current algebraic geometry module contains
1420 permanent mathematical test cases.

| Research module | Tests |
|---|---:|
| Multivariate Polynomial Rings | 25 |
| Polynomial Ideal Operations | 30 |
| Groebner Bases | 35 |
| Affine Algebraic Varieties | 30 |
| Foundational Projective Geometry | 24 |
| Projective Algebraic Sets | 80 |
| SymPy and Cross-engine Verification | 135 |
| Projective Cross-engine Infrastructure | 664 |
| Reduced Structure Cross-engine Verification | 266 |
| Primary Decomposition and Embedded Components | 40 |
| Characteristic-dependent Multiplicity | 91 |
| **Total** | **1420** |

Validated topics include:

- Polynomial arithmetic and monomial orderings
- Polynomial differentiation and factorization
- Ideal membership, inclusion, and equality
- Ideal sums, products, intersections, and powers
- Ideal quotients, radicals, and saturation
- Prime and maximal ideals
- S-polynomials and Buchberger's criterion
- Educational implementations of Buchberger's algorithm
- Reduced Groebner bases and polynomial system solving
- Affine algebraic sets and irreducible components
- Zariski topology and finite-field point enumeration
- Polynomial maps
- Projective spaces and homogeneous coordinates
- Homogeneous polynomials and homogeneous ideals
- Projective algebraic set construction
- Projective point membership
- Homogeneous defining ideals
- Projective unions and intersections
- Empty projective sets and irrelevant ideals
- Saturation of homogeneous ideals
- Radical ideals and reduced projective structures
- Nilpotent elements in homogeneous quotient rings
- Projective point enumeration over prime and extension fields
- Projective coordinate normalization and scaling invariance
- Finite-field line and conic cardinalities
- Exact finite-field conic parametrization
- Characteristic-dependent projective intersections
- Finite-field projective vanishing equations
- Exhaustive conic enumeration over GF(256) and GF(625)

### Projective Cross-engine Infrastructure

The dedicated projective cross-engine test module contains
664 collected tests covering canonical polynomial representations,
coefficient domains, projective coordinate normalization,
scaling invariance, invalid input rejection, projective space
cardinality, exact projective point-set comparisons, conic
parametrization, reduced point-set equality, characteristic-dependent
intersections, exact rational projective points,
ideal sums, intersections and products, commutativity,
non-reduced ideal distinctions, and zero and unit ideal identities.

The module uses SymPy and a separate SageMath worker process
for exact polynomial, ideal-operation, and projective
point-set comparisons.

See [Projective Cross-engine Tests](tests/test_projective_cross_engine.py)
and [Mathematical Test Coverage](docs/test_coverage.md).

### Reduced Structure Cross-engine Verification

The dedicated reduced structure module contains 266 permanent
test cases over QQ and GF(p), where p is one of
2, 3, 5, 7, 17, and 101.

| Validation category | Tests |
|---|---:|
| Radical ideal comparisons | 84 |
| Unsupported input rejection | 7 |
| Redundant generator invariance | 7 |
| Reduced quotient ring verification | 84 |
| Element and nilradical nilpotency | 84 |
| Total | 266 |

The module compares independent monomial radical computations
and exact SymPy polynomial reductions with native
SageMath/Singular ideal and quotient ring operations.

Validation includes radical containment and idempotence,
reduced ring classification, integral domains, zero rings,
quotient homomorphisms, zero divisors, and minimal positive
nilpotency indices.

The nilpotency tests also verify powers of the nilradical
as an ideal, distinguishing its nilpotency index from
the indices of individual elements.

See [Reduced Structure Tests](tests/test_reduced_structure_cross_engine.py).

The independent radical algorithm is restricted to monomial
ideals. Power checks up to exponent eight are sufficient
for the selected examples, but do not constitute a general
nilpotency-index algorithm.

Projective algebraic geometry remains under development.
Permanent projective point-set and ideal-operation comparisons
are now implemented. Cross-engine radical, quotient ring,
and nilpotency tests are also implemented for selected
monomial ideals. Primary decomposition is implemented for
selected ideal structures. Characteristic-dependent multiplicities
are validated for the polynomial family x^n - y^n.
Dedicated Frobenius, separability, Groebner basis,
ideal-membership, and serialization tests remain under development.

See [Computational Algebraic Geometry](docs/algebraic_geometry.md)
for mathematical foundations and detailed research scope.

### Primary Decomposition and Embedded Components

The dedicated SageMath module contains 40 permanent
unittest methods evaluated over seven coefficient fields:
QQ and GF(p) for p in {2, 3, 5, 7, 17, 101}.

| Validation category | Tests |
|---|---:|
| Primary decomposition | 8 |
| Associated and minimal primes | 8 |
| Embedded components | 8 |
| Exact ideal reconstruction | 8 |
| Primary component validation | 8 |
| Total | 40 |

The suite evaluates 280 mathematical configurations
through unittest subtests. These configurations are not
counted as additional collected test methods.

Validation includes exact ideal reconstruction,
primary component properties, prime radicals,
associated and minimal primes, embedded components,
annihilator witnesses, saturation, and irredundancy.

Independent monomial least-common-multiple computations
provide exact reconstruction oracles for selected examples.

See [Primary Decomposition Tests](sage_tests/test_primary_decomposition.py).

Run the dedicated module with:

```bash
sage -python -m unittest discover     -s sage_tests     -p test_primary_decomposition.py -v
```

The recorded targeted regression passed all 40 tests.
The suite validates selected structures rather than
a general primary decomposition implementation.

### Characteristic-dependent Multiplicity

The dedicated cross-engine module contains 91 permanent
parameterized tests over seven coefficient fields and
13 polynomial exponents.

| Validation metric | Value |
|---|---:|
| Coefficient fields | 7 |
| Polynomial exponents | 13 |
| Permanent test configurations | 91 |
| Reduced structures | 74 |
| Non-reduced structures | 17 |
| Maximum nilradical index | 49 |
| Recorded targeted runtime | 4.73 seconds |

The suite compares exact factorization, radical ideals,
characteristic-dependent multiplicities, and nilpotency
power states using SymPy and SageMath.

See [Characteristic Multiplicity Tests](tests/test_characteristic_multiplicity.py).

```bash
uv run --locked pytest tests/test_characteristic_multiplicity.py -q -W error
```

The recorded targeted regression passed all 91 tests.
The results concern the selected polynomial family,
not arbitrary polynomial ideals.

## Computational Architecture

The laboratory uses two independent execution environments.

```mermaid
flowchart TD
    A[Scientific Computing Laboratory]
    A --> B[uv-managed Python]
    A --> C[SageMath Runtime]
    B --> D[NumPy and SciPy]
    B --> E[SymPy]
    B --> F[GMPY2 and Python-FLINT]
    B --> G[PARI/GP subprocess]
    C --> H[Singular]
    C --> I[SageMath Mathematical Libraries]
    D --> J[Mathematical Validation]
    E --> J
    F --> J
    G --> J
    H --> J
    I --> J
    J --> K[Cross-engine Verification]
    J --> L[Computational Benchmarks]
```

SageMath maintains its own runtime and bundled dependencies.
These dependencies are independent of the Python lockfile.

## Technology Stack

| Component | Recorded version |
|---|---|
| Processor | Apple M4 |
| Architecture | ARM64 |
| Operating System | macOS 15.7.9 |
| Python | 3.12.16 |
| SageMath | 10.9 |
| SageMath Python | 3.14.3 |
| NumPy | 2.5.5 |
| SciPy | 1.18.1 |
| SymPy | 1.14.0 |
| mpmath | 1.3.0 |
| Matplotlib | 3.11.2 |
| Pandas | 3.1.2 |
| Python-FLINT | 0.9.0 |
| GMPY2 | 2.3.2 |
| GMP | 6.3.0 |
| MPFR | 4.2.2 |
| MPC | 1.4.1 |
| Homebrew FLINT | 3.6.0 |
| PARI/GP | 2.19.1 |
| uv | 0.13.12 |
| pytest | 9.2.0 |
| Ruff | 0.17.6 |

See the [Environment Manifest](docs/environment.txt)
for the recorded configuration and dependency fingerprints.

## Repository Structure

```text
scientific-computing/
├── benchmarks/
│   └── benchmark_groebner_bases.py
├── docs/
│   ├── algebraic_geometry.md
│   ├── benchmark_methodology.md
│   ├── environment.txt
│   ├── reproducibility.md
│   └── test_coverage.md
├── notebooks/
│   └── environment-test.ipynb
├── sage_tests/
│   ├── test_abstract_algebra.py
│   ├── test_affine_varieties.py
│   ├── test_finite_fields.py
│   ├── test_groebner_bases.py
│   ├── test_ideal_operations.py
│   ├── test_multivariate_polynomials.py
│   ├── test_primary_decomposition.py
│   ├── test_projective_algebraic_sets.py
│   └── test_projective_varieties.py
├── tests/
│   ├── test_algebraic_geometry.py
│   ├── test_characteristic_multiplicity.py
│   ├── test_projective_cross_engine.py
│   ├── test_reduced_structure_cross_engine.py
│   ├── test_finite_fields.py
│   ├── test_number_theory.py
│   ├── test_numerical_linear_algebra.py
│   └── test_symbolic_mathematics.py
├── .gitignore
├── .python-version
├── pyproject.toml
├── uv.lock
└── README.md
```

Generated results and local virtual environments
are excluded from version control.

## Installation

### Prerequisites

- Git
- uv
- SageMath
- PARI/GP
- Appropriate native mathematical dependencies

### Clone the Repository

Authorized access to the private repository is required.

```bash
git clone git@github.com:chimans/scientific-computing.git
cd scientific-computing
```

### Reconstruct the Python Environment

```bash
uv python install 3.12.16
uv sync --locked
uv pip check
```

### Verify External Runtimes

```bash
sage --version
gp --version
```

For detailed instructions, see
[Computational Reproducibility](docs/reproducibility.md).

## Mathematical Validation

### Python Regression Suite

```bash
uv run --locked pytest tests -q -W error
```

Recorded result:

```text
1231 passed
```

### SageMath Regression Suite

```bash
sage -python -m unittest discover -s sage_tests -v
```

Recorded result:

```text
Ran 314 tests
OK
```

### Code Quality and Dependency Integrity

```bash
uv run --locked ruff check tests sage_tests benchmarks
uv pip check
```

See [Mathematical Test Coverage](docs/test_coverage.md)
for test inventories, validation methods, and limitations.

## Cross-engine Verification

Mathematical computations are compared across
multiple computational engines.

The algebraic geometry suite includes:

- 90 canonical Groebner basis comparisons
- 30 affine algebraic point-set comparisons
- 15 additional symbolic algebra test cases
- 252 canonical polynomial cross-engine comparisons
- 96 exact projective point-set cross-engine comparisons
- 84 cross-engine ideal-operation test cases
- 84 ideal-operation commutativity test cases
- 54 projective union and intersection point-set test cases
- 7 non-reduced ideal distinction test cases
- 7 zero and unit ideal identity test cases
- 84 radical ideal comparison test cases
- 14 radical input and generator invariance test cases
- 84 reduced quotient ring test cases
- 84 element and nilradical nilpotency test cases

Exact polynomial representations are compared
using consistent variable and monomial orderings.

Finite-field validation includes exhaustive
arithmetic comparisons, Frobenius automorphisms,
field trace and norm, irreducible polynomials,
and independent AES finite-field arithmetic.

Agreement between computational engines provides
additional evidence for the selected test cases,
but does not constitute formal verification.

## Computational Benchmarks

The permanent benchmark compares:

- SageMath with Singular
- SymPy Buchberger
- SymPy F5B

Four polynomial systems are evaluated with
two warmup runs and five measured repetitions
per system and engine.

### Run the Benchmark

```bash
uv run --locked python \
    benchmarks/benchmark_groebner_bases.py \
    --warmups 2 \
    --repeats 5 \
    --output results/benchmarks/groebner.json
```

### Recorded Benchmark Results

Median execution times in milliseconds:

| System | Singular | Buchberger | F5B |
|---|---:|---:|---:|
| Basic | 0.3118 | 0.1412 | 0.1513 |
| Cyclic-3 | 0.3086 | 0.2086 | 0.2170 |
| Katsura-2 | 0.3140 | 0.4522 | 0.4291 |
| Nonlinear | 0.3176 | 0.6345 | 0.7419 |

Recorded measured computations: 60.

Exact canonical basis agreement was verified
for the selected polynomial systems.

These measurements describe one local experiment.
They do not establish general algorithmic superiority.

See [Benchmark Methodology](docs/benchmark_methodology.md)
for experimental configuration and limitations.

## Research Notebooks

The laboratory includes a Jupyter notebook
for mathematical environment validation.

Register the project-specific kernel:

```bash
uv run --locked python -m ipykernel install \
    --user \
    --name mathematics \
    --display-name "Mathematics | Python 3.12"
```

With JupyterLab installed separately:

```bash
jupyter-lab --ip=127.0.0.1
```

The environment validation notebook was successfully
re-executed on 2026-12-03 using the project-specific
Mathematics kernel.

The verified execution includes:

- Python 3.12.16 on native ARM64.
- NumPy 2.5.5 and SciPy 1.18.1.
- SymPy 1.14.0.
- Python-FLINT 0.9.0 and GMP 6.3.0.
- Five successfully executed code cells.
- One preserved empty code cell.
- Zero execution errors.
- One generated Gaussian plot.
- Valid notebook structure and metadata.
- Successful Ruff lint and formatting checks.

The stored outputs represent the validated environment
at the recorded execution date. Re-execute the notebook
after dependency or runtime changes before using its
outputs as current research evidence.

## Documentation

| Document | Description |
|---|---|
| [Algebraic Geometry](docs/algebraic_geometry.md) | Mathematical foundations and research modules |
| [Test Coverage](docs/test_coverage.md) | Permanent mathematical validation inventory |
| [Benchmark Methodology](docs/benchmark_methodology.md) | Experimental design and performance measurements |
| [Reproducibility](docs/reproducibility.md) | Environment reconstruction and validation |
| [Environment Manifest](docs/environment.txt) | Recorded software versions and SHA-256 fingerprints |

## Research Roadmap

- [x] Numerical Linear Algebra
- [x] Symbolic Mathematics
- [x] Abstract Algebra and Group Theory
- [x] Computational Number Theory
- [x] Finite Fields
- [ ] Computational Algebraic Geometry
  - [x] Multivariate Polynomial Rings
  - [x] Ideal Operations
  - [x] Groebner Bases
  - [x] Affine Algebraic Varieties
  - [ ] Projective Algebraic Varieties
    - [x] Projective Spaces
    - [x] Homogeneous Polynomials
    - [x] Homogeneous Ideals
    - [ ] Projective Algebraic Sets
    - [ ] Homogenization and Dehomogenization
    - [ ] Affine Charts
    - [ ] Points at Infinity
    - [ ] Projective Curves
    - [ ] Finite-field Projective Varieties
    - [ ] Projective Morphisms
    - [ ] Cross-engine Verification
  - [ ] Dimension and Coordinate Rings
  - [ ] Singularities and Jacobian Criterion
  - [ ] Elimination Theory
  - [ ] Final Algebraic Geometry Validation
- [ ] Elliptic Curves
- [ ] Isogenies
- [ ] Lattices and LLL
- [ ] Classical Cryptography
- [ ] Expanded Cross-library Verification
- [ ] Automated Validation Workflow
- [ ] Clean-clone Reproducibility Validation

## Reproducibility and Scientific Limitations

Python dependencies are managed through uv.lock.
External mathematical runtimes must be provisioned
and verified independently.

The current validation checkpoint was recorded
on one Apple Silicon macOS environment.

Passing tests do not establish:

- Correctness for arbitrary mathematical inputs
- Formal verification of computer algebra systems
- Complete mathematical domain coverage
- Cross-platform reproducibility
- General algorithm complexity guarantees
- Production-grade cryptographic security

The laboratory is intended for mathematical research,
experimentation, and educational validation.

## Author

Chiman Soltanian

## Project Status

Active research and development.

Current recorded milestone: 1545 passing mathematical tests,
including 1420 algebraic geometry test cases.
