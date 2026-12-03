# Computational Reproducibility

## 1. Purpose

This document describes the procedure for reconstructing
the scientific computing laboratory and repeating its
mathematical validation experiments.

The laboratory separates dependency management,
mathematical correctness, and performance measurement.

## 2. Recorded Environment

The reference configuration is documented in:

[Environment Manifest](environment.txt)

The manifest records hardware architecture,
operating system, development tools, mathematical
libraries, Python dependencies, and SageMath runtime.

It also records SHA-256 fingerprints of the
principal dependency configuration files.

## 3. Repository Configuration

The primary reproducibility files are:

| File | Purpose |
|---|---|
| `.python-version` | Python version selection |
| `pyproject.toml` | Project dependency declarations |
| `uv.lock` | Resolved Python dependency graph |
| `docs/environment.txt` | Recorded runtime configuration |

The lockfile is the authoritative source for
resolved Python dependencies.

The environment manifest describes the reference
configuration but does not replace the lockfile.

## 4. External Dependencies

The following tools must be available separately:

- Git
- uv
- SageMath
- PARI/GP

Native mathematical libraries may also be required
depending on the operating system, available wheels,
and selected computational backends.

SageMath maintains an independent runtime and
bundled mathematical dependencies.

Its dependencies are not managed by uv.lock.

## 5. Repository Reconstruction

Clone the private repository using an authorized
GitHub account and configured SSH authentication.

```bash
git clone git@github.com:chimans/scientific-computing.git
cd scientific-computing
```

Record the exact repository revision:

```bash
git rev-parse HEAD
```

A specific research checkpoint should be identified
by its Git commit hash.

## 6. Python Environment Reconstruction

Install the required Python version:

```bash
uv python install 3.12
```

The reference interpreter version is Python 3.12.16.

For closer version matching:

```bash
uv python install 3.12.16
```

Synchronize dependencies without modifying the lockfile:

```bash
uv sync --locked
```

Verify the runtime:

```bash
uv run --locked python --version
uv pip check
```

The Python version selection and installed interpreter
must be checked against the recorded manifest.

## 7. SageMath Runtime Verification

Verify that SageMath is available:

```bash
sage --version
```

The reference SageMath version is 10.9.

Inspect its independent Python runtime:

```bash
sage -python -c "import platform; print(platform.python_version()); print(platform.machine())"
```

The SageMath Python version may differ from
the uv-managed Python version.

## 8. Mathematical Validation

### 8.1 Python Regression Suite

```bash
uv run --locked pytest tests -q -W error
```

Expected checkpoint result:

    1231 passed

### 8.2 SageMath Regression Suite

```bash
sage -python -m unittest discover -s sage_tests
```

Expected checkpoint result:

    Ran 314 tests
    OK

### 8.3 Combined Validation

The recorded checkpoint contains:

| Test suite | Tests |
|---|---:|
| Python | 1231 |
| SageMath | 314 |
| Total | 1545 |

These counts describe the current research checkpoint.

They may increase as additional mathematical
modules are implemented.

See [Mathematical Test Coverage](test_coverage.md)
for detailed validation scope.

### 8.4 Primary Decomposition Validation

Execute the dedicated SageMath module:

```bash
sage -python -m unittest discover     -s sage_tests     -p test_primary_decomposition.py -v
```

Expected checkpoint result:

    Ran 40 tests
    OK

The module evaluates 280 mathematical configurations
through 40 unittest methods over seven coefficient fields.

The recorded full regression passed 1231 Python tests
and 314 SageMath tests, for a total of 1545 tests.

The combined full regression time was 52.015 seconds
on the recorded Apple M4 environment.

Execution times are environment-dependent observations,
not reproducibility requirements or performance guarantees.

### 8.5 Characteristic Multiplicity Validation

Execute the dedicated cross-engine module:

```bash
uv run --locked pytest tests/test_characteristic_multiplicity.py -q -W error
```

Expected checkpoint result:

    91 passed

Recorded targeted runtime: 4.73 seconds.

The module evaluates seven coefficient fields and
13 polynomial exponents using exact arithmetic.

The full recorded regression contains 1231 Python
tests and 314 SageMath tests, totaling 1545 tests.

The combined test execution time was 52.015 seconds.
Execution times may vary across hardware and runs.

The recorded configuration uses the locked Python
environment and the separately installed SageMath runtime.

## 9. Code Quality

```bash
uv run --locked ruff check tests sage_tests benchmarks
uv pip check
```

Lint validation checks selected source-code
quality rules.

It does not establish mathematical correctness
or complete software security.

## 10. Benchmark Reproduction

```bash
uv run --locked python \
    benchmarks/benchmark_groebner_bases.py \
    --warmups 2 \
    --repeats 5 \
    --output results/benchmarks/groebner.json
```

The benchmark performs 60 measured computations
under the recorded configuration.

Execution times may differ across repeated runs,
hardware platforms, and software versions.

Exact canonical basis agreement is required
for the selected polynomial systems.

See [Benchmark Methodology](benchmark_methodology.md)
for experimental design and limitations.

## 11. Jupyter Research Environment

Register the project-specific Python kernel:

```bash
uv run --locked python -m ipykernel install \
    --user \
    --name mathematics \
    --display-name "Mathematics | Python 3.12"
```

JupyterLab is maintained separately from the
project dependency environment.

If JupyterLab is installed, it can be started
from the repository root:

```bash
jupyter-lab --ip=127.0.0.1
```

Select the Mathematics kernel when executing
project notebooks.

The SageMath kernel requires an appropriate
SageMath installation and kernel registration.

### Notebook Execution Checkpoint

The environment validation notebook was successfully
re-executed on 2026-12-03 using the Mathematics kernel
and the project's locked Python environment.

The execution was performed through `nbclient`
from the separately managed JupyterLab tool environment.

Verified results:

| Property | Result |
|---|---|
| Python | 3.12.16 |
| Architecture | ARM64 |
| SymPy | 1.14.0 |
| Notebook format | 4 |
| Total code cells | 6 |
| Executed code cells | 5 |
| Empty code cells | 1 |
| Execution errors | 0 |
| Generated PNG plots | 1 |
| Runtime version checks | 7 passed |
| Notebook schema validation | Passed |
| Ruff lint and formatting | Passed |

The notebook was validated before being saved.
The saved file was independently inspected to confirm
the updated runtime versions and execution outputs.

To repeat the execution, launch JupyterLab,
select the Mathematics kernel, restart the kernel,
run all nonempty cells, and save the notebook.

Stored outputs are historical execution evidence.
Re-execute notebooks after dependency or runtime
changes before using their outputs as current
research evidence.

The recorded execution does not establish bitwise
reproducibility or cross-platform equivalence.

The kernel reported an unencrypted TCP transport
warning. Transport hardening remains a separate
security task. Do not execute sensitive workloads
until the relevant transport security requirements
have been addressed.

## 12. Exact and Numerical Reproducibility

Exact algebraic computations are validated
through equality, algebraic identities,
canonical representations, and finite enumeration.

Numerical computations use explicit tolerances
where floating-point equality is inappropriate.

Numerical results may vary with:

- Floating-point arithmetic.
- BLAS and LAPACK implementations.
- Processor architecture.
- Mathematical library versions.
- Algorithm selection.

Performance reproducibility must be considered
separately from mathematical reproducibility.

## 13. Research Data Management

The repository tracks:

- Mathematical test source code.
- Benchmark source code.
- Dependency declarations and lockfiles.
- Research notebooks.
- Research documentation.

Generated benchmark reports and temporary
computational outputs are stored locally
under the ignored results directory.

These outputs are not automatically archived
by Git.

Publication-grade research should preserve
the exact raw data, source revision,
experimental configuration, and provenance.

## 14. Reproducibility Limitations

The current checkpoint has been validated
on one Apple Silicon macOS environment.

The following have not yet been established:

- Independent clean-clone validation of this checkpoint.
- Cross-platform compatibility.
- Bitwise numerical reproducibility across architectures.
- Identical performance across hardware platforms.
- Fully automated external runtime provisioning.
- Continuous integration across operating systems.
- Complete mathematical or cryptographic correctness.

A successful local regression run is evidence
for the recorded configuration, not a proof
of universal reproducibility.

## 15. Future Reproducibility Improvements

- Clean-clone regression validation.
- Automated dependency integrity checks.
- Continuous integration.
- External runtime version management.
- Research release identifiers.
- Archived benchmark datasets.
- Automated notebook execution.
- Cross-platform validation.
- Expanded computational provenance.

## 16. Related Documentation

- [Project README](../README.md)
- [Computational Algebraic Geometry](algebraic_geometry.md)
- [Mathematical Test Coverage](test_coverage.md)
- [Benchmark Methodology](benchmark_methodology.md)
- [Environment Manifest](environment.txt)
