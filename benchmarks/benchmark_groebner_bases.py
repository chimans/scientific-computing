"""Reproducible Groebner basis microbenchmarks."""

import argparse
import json
import platform
import statistics
import subprocess
import sys
from datetime import UTC, datetime
from pathlib import Path
from time import perf_counter_ns

import sympy as sp

x, y, z = sp.symbols("x y z")

SYSTEMS = {
    "Basic": [
        "x**2-y",
        "x*y-1",
    ],
    "Cyclic-3": [
        "x+y+z",
        "x*y+y*z+z*x",
        "x*y*z-1",
    ],
    "Katsura-2": [
        "x+2*y+2*z-1",
        "x**2+2*y**2+2*z**2-x",
        "2*x*y+2*y*z-y",
    ],
    "Nonlinear": [
        "x**2+y*z-1",
        "y**2+x*z-1",
        "z**2+x*y-1",
    ],
}


SAGE_WORKER = """
import json
import platform
import sys
from time import perf_counter_ns

from sage.all import QQ, PolynomialRing
from sage.version import version

payload = json.load(sys.stdin)

R = PolynomialRing(
    QQ,
    names=("x", "y", "z"),
    order="degrevlex",
)

results = {}

for name, expressions in payload["systems"].items():
    generators = [R(f) for f in expressions]

    samples = []
    reference = None

    total = (
        payload["warmups"]
        + payload["repeats"]
    )

    for i in range(total):
        start = perf_counter_ns()

        I = R.ideal(generators)
        basis = I.groebner_basis(
            algorithm="libsingular:std"
        )

        elapsed = perf_counter_ns() - start

        canonical = sorted([
            sorted([
                [
                    list(map(int, exponent)),
                    str(coefficient),
                ]
                for exponent, coefficient
                in f.dict().items()
            ])
            for f in basis
        ])

        if reference is None:
            reference = canonical
        else:
            assert canonical == reference

        if i >= payload["warmups"]:
            samples.append(elapsed)

    results[name] = {
        "basis": reference,
        "samples_ns": samples,
    }

print(json.dumps({
    "sage_version": version,
    "architecture": platform.machine(),
    "results": results,
}))
"""


def canonical_sympy_basis(basis):
    """Serialize exact rational polynomial coefficients."""
    return sorted(
        [
            sorted(
                [
                    [
                        list(exponent),
                        str(sp.Rational(coefficient)),
                    ]
                    for exponent, coefficient in polynomial.terms()
                ]
            )
            for polynomial in basis.polys
        ]
    )


def summarize(samples):
    """Convert nanosecond samples to millisecond statistics."""
    values = [sample / 1_000_000 for sample in samples]

    return {
        "samples_ns": samples,
        "count": len(samples),
        "min_ms": min(values),
        "median_ms": statistics.median(values),
        "mean_ms": statistics.mean(values),
        "max_ms": max(values),
        "stddev_ms": statistics.pstdev(values),
    }


def run_sage(warmups, repeats):
    """Execute Singular benchmarks in SageMath."""
    payload = {
        "systems": SYSTEMS,
        "warmups": warmups,
        "repeats": repeats,
    }

    completed = subprocess.run(
        ["sage", "-python", "-c", SAGE_WORKER],
        input=json.dumps(payload),
        capture_output=True,
        text=True,
        check=True,
        timeout=300,
    )

    return json.loads(completed.stdout)


def run_sympy(
    expressions,
    method,
    warmups,
    repeats,
):
    """Execute one SymPy algorithm repeatedly."""
    generators = [
        sp.sympify(
            expression,
            locals={"x": x, "y": y, "z": z},
        )
        for expression in expressions
    ]

    samples = []
    reference = None

    for i in range(warmups + repeats):
        start = perf_counter_ns()

        basis = sp.groebner(
            generators,
            x,
            y,
            z,
            order="grevlex",
            domain=sp.QQ,
            method=method,
        )

        elapsed = perf_counter_ns() - start

        canonical = canonical_sympy_basis(basis)

        if reference is None:
            reference = canonical
        else:
            assert canonical == reference

        if i >= warmups:
            samples.append(elapsed)

    return {
        "basis": reference,
        "samples_ns": samples,
    }


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
    )

    parser.add_argument(
        "--warmups",
        type=int,
        default=2,
    )

    parser.add_argument(
        "--repeats",
        type=int,
        default=5,
    )

    parser.add_argument(
        "--output",
        type=Path,
        default=Path("results/benchmarks/groebner.json"),
    )

    args = parser.parse_args()

    if args.warmups < 0:
        parser.error("--warmups must be non-negative")

    if args.repeats < 1:
        parser.error("--repeats must be positive")

    sage = run_sage(
        args.warmups,
        args.repeats,
    )

    report = {
        "timestamp_utc": datetime.now(UTC).isoformat(),
        "environment": {
            "platform": platform.platform(),
            "architecture": platform.machine(),
            "python": platform.python_version(),
            "sympy": sp.__version__,
            "sage": sage["sage_version"],
            "sage_architecture": sage["architecture"],
        },
        "configuration": {
            "field": "QQ",
            "order": "grevlex",
            "warmups": args.warmups,
            "repeats": args.repeats,
            "systems": SYSTEMS,
        },
        "results": {},
    }

    print("GROEBNER BASIS BENCHMARK")
    print("=" * 72)

    print(f"{'System':<16}{'Singular':>14}{'Buchberger':>14}{'F5B':>14}")

    print("-" * 72)

    measurements = 0

    for name, expressions in SYSTEMS.items():
        singular = sage["results"][name]

        buchberger = run_sympy(
            expressions,
            "buchberger",
            args.warmups,
            args.repeats,
        )

        f5b = run_sympy(
            expressions,
            "f5b",
            args.warmups,
            args.repeats,
        )

        assert singular["basis"] == buchberger["basis"] == f5b["basis"], (
            f"Basis mismatch: {name}"
        )

        engines = {
            "singular": singular,
            "buchberger": buchberger,
            "f5b": f5b,
        }

        row = {
            "basis_equal": True,
            "canonical_basis": singular["basis"],
            "engines": {},
        }

        for engine, result in engines.items():
            samples = result["samples_ns"]

            assert len(samples) == args.repeats
            assert all(sample > 0 for sample in samples)

            measurements += len(samples)

            row["engines"][engine] = summarize(samples)

        report["results"][name] = row

        a = row["engines"]["singular"]["median_ms"]
        b = row["engines"]["buchberger"]["median_ms"]
        c = row["engines"]["f5b"]["median_ms"]

        print(f"{name:<16}{a:>14.4f}{b:>14.4f}{c:>14.4f}")

    expected = len(SYSTEMS) * 3 * args.repeats

    assert measurements == expected

    report["verification"] = {
        "all_bases_equal": True,
        "systems": len(SYSTEMS),
        "measured_computations": measurements,
        "warmup_computations": (len(SYSTEMS) * 3 * args.warmups),
    }

    args.output.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    args.output.write_text(
        json.dumps(
            report,
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )

    print("-" * 72)
    print("Unit: milliseconds (median)")
    print("Exact basis verification: PASSED")
    print("Measured computations:", measurements)
    print("Report:", args.output)

    return 0


if __name__ == "__main__":
    sys.exit(main())
