# Scientific Computing Laboratory

A reproducible computational mathematics research environment
focused on exact algebra, numerical computation, number theory,
finite fields, algebraic geometry, and mathematical cryptography.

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

## Technology Stack

| Component | Version |
|---|---|
| Architecture | Apple Silicon ARM64 |
| Python | 3.12.16 |
| SageMath | 10.9 |
| NumPy | 2.5.5 |
| SciPy | 1.18.1 |
| SymPy | 1.14.0 |
| mpmath | 1.3.0 |
| Python-FLINT | 0.9.0 |
| GMPY2 | 2.3.2 |
| PARI/GP | 2.19.1 |
| Pytest | 9.2.0 |
| Ruff | 0.17.6 |

Python dependencies are managed using uv and a version-controlled
lockfile. SageMath and PARI/GP are external system dependencies.

## Project Structure

```text
scientific-computing/
├── notebooks/
├── sage_tests/
├── tests/
├── .gitignore
├── .python-version
├── pyproject.toml
├── uv.lock
└── README.md
```

## Installation

Prerequisites:

- Git
- uv
- SageMath
- PARI/GP

Clone the repository:

```bash
git clone git@github.com:chimans/scientific-computing.git
cd scientific-computing
```

Reproduce the Python environment:

```bash
uv python install 3.12
uv sync --locked
```

## Mathematical Validation

Current validation milestone:

| Mathematical Domain | Tests |
|---|---:|
| Numerical Linear Algebra | 15 |
| Symbolic Mathematics | 20 |
| Abstract Algebra and Group Theory | 25 |
| Computational Number Theory | 25 |
| Finite Fields | 40 |
| Total | 125 |

### Python Test Suite

```bash
uv run --locked pytest tests -v -W error::DeprecationWarning
```

### SageMath Test Suite

```bash
sage -python -m unittest discover -s sage_tests -v
```

### Code Quality

```bash
uv run --locked ruff check tests sage_tests
uv run --locked ruff format --check tests sage_tests
uv pip check
```

## Cross-engine Verification

Mathematical computations are validated across multiple
computational engines:

- Native Python
- NumPy and SciPy
- SymPy
- GMPY2
- FLINT
- PARI/GP
- SageMath

Finite field validation includes exhaustive arithmetic comparisons,
Frobenius automorphisms, field trace and norm, irreducible
polynomials, and independent AES finite field arithmetic.

## Research Roadmap

- [x] Numerical Linear Algebra
- [x] Symbolic Mathematics
- [x] Abstract Algebra and Group Theory
- [x] Computational Number Theory
- [x] Finite Fields
- [ ] Algebraic Geometry
- [ ] Elliptic Curves
- [ ] Isogenies
- [ ] Lattices and LLL
- [ ] Classical Cryptography
- [ ] Cross-library Verification
- [ ] Automated Validation Workflow

## Reproducibility

The Python environment is reproducible through uv.lock.
External mathematical software must be installed separately.

## Research Disclaimer

This repository is intended for mathematical research,
experimentation, and educational validation.

Cryptographic experiments are not audited production-grade
cryptographic implementations.

## Status

Active development.

Current milestone: 125 passing mathematical tests.
