# Computational Benchmark Methodology

## 1. Overview

This document describes the experimental methodology
used to compare Groebner basis computation across
selected computer algebra systems.

The benchmark evaluates computational performance
while requiring exact mathematical agreement.

Performance measurements are maintained separately
from the permanent mathematical correctness tests.

## 2. Research Objectives

- Compare selected Groebner basis implementations.
- Measure execution time under a recorded configuration.
- Verify exact agreement between computational engines.
- Preserve machine-readable experimental results.
- Establish a reproducible benchmarking procedure.
- Document experimental assumptions and limitations.

## 3. Mathematical Foundations

Let K be a field and let

$$
R=K[x_1,\ldots,x_n]
$$

be a multivariate polynomial ring equipped with
a fixed monomial ordering.

For a polynomial ideal

$$
I=\langle f_1,\ldots,f_m\rangle,
$$

a finite subset G of I is a Groebner basis if

$$
\langle \operatorname{LM}(g):g\in G\rangle
=
\langle \operatorname{LM}(f):
f\in I,\ f\neq0\rangle.
$$

Here LM denotes the leading monomial with respect
to the selected monomial ordering.

For a fixed monomial ordering over a field,
the reduced Groebner basis of an ideal is unique.

This uniqueness provides a mathematical basis
for exact cross-engine comparison.

## 4. Computational Engines

### 4.1 Singular

Singular is a computer algebra system specialized
in polynomial computation, commutative algebra,
and algebraic geometry.

The benchmark uses Singular through the SageMath
computational environment.

The recorded Singular timings describe the selected
SageMath/Singular computation path, not every
algorithm available in Singular.

### 4.2 SymPy Buchberger

The Buchberger algorithm constructs a Groebner basis
through polynomial reduction and S-polynomials.

For nonzero polynomials f and g, let

$$
m=\operatorname{lcm}
(\operatorname{LM}(f),\operatorname{LM}(g)).
$$

The S-polynomial is

$$
S(f,g)
=
\frac{m}{\operatorname{LT}(f)}f
-
\frac{m}{\operatorname{LT}(g)}g.
$$

Buchberger's criterion states that a generating
set G is a Groebner basis if the S-polynomial
of every pair of distinct elements reduces to zero
with respect to G.

The benchmark uses SymPy's Buchberger implementation,
not the educational implementation in the test suite.

### 4.3 SymPy F5B

F5B is a signature-based Groebner basis algorithm
available in SymPy.

Signature-based methods use information about
polynomial representations to identify certain
redundant computations and reductions.

The benchmark evaluates SymPy's F5B implementation.

The results must not be interpreted as a comparison
against every implementation of the F5 algorithm.

## 5. Experimental Environment

The recorded benchmark was executed on 2026-12-02.

| Component | Recorded value |
|---|---|
| Hardware | MacBook Air M4 |
| Memory | 16 GB |
| Operating system | macOS 15.7.9 |
| Architecture | ARM64 |
| Python | 3.12.16 |
| SageMath | 10.9 |
| SymPy | 1.14.0 |
| Dependency manager | uv |

The Python environment is managed through the
version-controlled uv.lock file.

SageMath is an external computational runtime.

Both recorded Python and SageMath architectures
are ARM64.

## 6. Polynomial Systems

The benchmark contains four selected systems:

| System | General category |
|---|---|
| Basic | Elementary polynomial system |
| Cyclic-3 | Cyclic polynomial system |
| Katsura-2 | Katsura polynomial system |
| Nonlinear | Selected nonlinear polynomial system |

The authoritative polynomial definitions are
maintained in the benchmark source file:

[benchmark_groebner_bases.py](../benchmarks/benchmark_groebner_bases.py)

The recorded configuration uses rational
coefficients and graded reverse lexicographic
monomial ordering.

The systems are small computational examples.
They do not represent the full range of
Groebner basis problems encountered in research.

## 7. Experimental Configuration

| Parameter | Value |
|---|---:|
| Polynomial systems | 4 |
| Computational methods | 3 |
| Warmup runs per system and method | 2 |
| Measured repetitions per system and method | 5 |
| Total warmup computations | 24 |
| Total measured computations | 60 |

The number of measured computations is

$$
N=4\cdot3\cdot5=60.
$$

The number of warmup computations is

$$
N_w=4\cdot3\cdot2=24.
$$

Warmup measurements are excluded from the
reported execution-time statistics.

## 8. Statistical Methodology

Let

$$
T=(t_1,t_2,\ldots,t_n)
$$

denote the measured execution times for one
polynomial system and computational method.

### 8.1 Median

The primary comparison metric is the median
execution time.

For five ordered observations,

$$
t_{(1)}\leq t_{(2)}\leq
t_{(3)}\leq t_{(4)}\leq t_{(5)},
$$

the median is

$$
\operatorname{median}(T)=t_{(3)}.
$$

The median is less sensitive to isolated
extreme observations than the arithmetic mean.

### 8.2 Arithmetic Mean

The arithmetic mean is

$$
\overline{t}
=
\frac{1}{n}\sum_{i=1}^{n}t_i.
$$

### 8.3 Dispersion

The benchmark report includes a standard
deviation statistic describing timing variation.

The precise implementation and normalization
convention are defined in the benchmark source.

A small number of observations is insufficient
for strong statistical inference.

### 8.4 Minimum and Maximum

The minimum and maximum provide the observed
execution-time range.

$$
t_{\min}=\min(T),
\qquad
t_{\max}=\max(T).
$$

The recorded statistics must satisfy

$$
0<t_{\min}
\leq\operatorname{median}(T)
\leq t_{\max}.
$$

### 8.5 Time Units

Raw timing samples are stored in nanoseconds.

Reported summary values are expressed in
milliseconds using

$$
t_{\mathrm{ms}}
=
\frac{t_{\mathrm{ns}}}{10^6}.
$$

## 9. Mathematical Correctness Verification

Execution time alone is insufficient to evaluate
a computer algebra computation.

The benchmark requires exact agreement between
canonical Groebner basis representations.

For the selected systems, the expected comparison
is

$$
G_{\mathrm{Singular}}
=
G_{\mathrm{Buchberger}}
=
G_{\mathrm{F5B}},
$$

after the appropriate canonical representation
has been applied.

This comparison is performed under compatible
coefficient fields and monomial orderings.

Exact agreement provides evidence of computational
consistency for the selected examples.

It does not constitute formal verification of
the underlying computer algebra systems.

## 10. Recorded Benchmark Results

The following values are the recorded median
execution times from the final benchmark run
on 2026-12-02.

All values are expressed in milliseconds.

| System | Singular | Buchberger | F5B |
|---|---:|---:|---:|
| Basic | 0.3118 | 0.1412 | 0.1513 |
| Cyclic-3 | 0.3086 | 0.2086 | 0.2170 |
| Katsura-2 | 0.3140 | 0.4522 | 0.4291 |
| Nonlinear | 0.3176 | 0.6345 | 0.7419 |

| Validation | Result |
|---|---|
| Measured computations | 60 |
| Exact basis verification | Passed |
| Benchmark execution | Passed |
| Ruff lint validation | Passed |

## 11. Interpretation of Results

SymPy's Buchberger implementation recorded
the lowest median execution time for the Basic
and Cyclic-3 systems.

The SageMath/Singular computation path recorded
the lowest median execution time for the
Katsura-2 and Nonlinear systems.

These observations apply only to the recorded
systems and experimental configuration.

The measurements do not establish that one
algorithm or computational engine is universally
faster than another.

Differences in language overhead, internal data
structures, polynomial representations, and
runtime interfaces may affect the comparison.

## 12. Machine-readable Research Results

The benchmark produces a JSON report containing
experimental configuration, environment information,
raw timing samples, and summary statistics.

The default location used in the recorded run is

    results/benchmarks/groebner.json

The results directory is excluded from Git
through the repository's .gitignore configuration.

The benchmark source and recorded summary
are version-controlled as research documentation.

Raw local results can be regenerated by executing
the benchmark.

For future publication-grade experiments, raw
datasets should also be archived with explicit
version identifiers and provenance information.

## 13. Reproducing the Benchmark

Execute the following commands from the
repository root.

### 13.1 Environment Preparation

```bash
uv sync --locked
uv pip check
```

SageMath must be installed and accessible
through the sage command.

### 13.2 Benchmark Execution

```bash
uv run --locked python \
    benchmarks/benchmark_groebner_bases.py \
    --warmups 2 \
    --repeats 5 \
    --output results/benchmarks/groebner.json
```

### 13.3 Code Quality

```bash
uv run --locked ruff check \
    benchmarks/benchmark_groebner_bases.py
```

### 13.4 Result Inspection

```bash
uv run --locked python -m json.tool \
    results/benchmarks/groebner.json
```

Reproduced execution times may differ from
the recorded values.

Mathematical correctness should remain consistent
under compatible computational environments.

## 14. Experimental Limitations

The current benchmark has the following limitations:

- Only four selected polynomial systems.
- Only five measured repetitions per configuration.
- Only one recorded hardware platform.
- No controlled CPU frequency measurements.
- No controlled thermal-state measurements.
- No independent memory-consumption benchmark.
- No systematic scaling study.
- No confidence intervals or significance tests.
- Potential differences in runtime and API overhead.
- No comprehensive algorithm complexity analysis.

The benchmark is intended as an initial
research infrastructure validation.

It is not a publication-grade comparative
performance study.

## 15. Future Benchmark Extensions

Future experimental work may include:

- Larger polynomial systems.
- Additional coefficient fields.
- Multiple monomial orderings.
- Increasing numbers of variables and generators.
- Polynomial degree scaling.
- Memory consumption measurements.
- Randomized experimental execution order.
- Independent process-level repetitions.
- Controlled hardware and thermal conditions.
- Statistical confidence intervals.
- Sparse and dense polynomial comparisons.
- Cryptographic polynomial systems.
- Reproducible archival of raw experimental data.

## 16. References

1. David A. Cox, John Little, and Donal O'Shea.
   *Ideals, Varieties, and Algorithms*.
   Fourth edition, Springer, 2015.

2. Jean-Charles Faugere.
   *A New Efficient Algorithm for Computing
   Groebner Bases Without Reduction to Zero (F5)*.
   ISSAC, 2002.

3. [Singular](https://www.singular.uni-kl.de/)

4. [SageMath Documentation](https://doc.sagemath.org/)

5. [SymPy Documentation](https://docs.sympy.org/)
