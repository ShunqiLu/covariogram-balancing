"""Recompute numerical values and compare them with the archived data."""

from __future__ import annotations

import csv
from dataclasses import asdict
from fractions import Fraction
import json
from math import isclose
from pathlib import Path
from time import perf_counter

from ehrhart_fswa import (
    block_asymptotic, distribution_experiment, experiment,
    generating_function_experiment, mldsa_acvp_audit, mldsa_case,
    mldsa_fiber, parameter_experiment, performance_experiment,
    quantitative_rearrangement_experiment, sampler_benchmark,
    sensitivity_experiment, structure_experiment,
)
import polytope_transfer_phase_scan
import structural_threshold_scan
from minkowski_sum_phase_table import sharp_row

DATA = Path(__file__).resolve().parents[1] / "data"
VARIABLE_FIELDS = {
    "baseline.csv": {"elapsed_seconds"},
    "sampler_benchmark.csv": {"mean_microseconds", "median_microseconds", "p95_microseconds"},
    "performance.csv": {"wall_seconds", "python_peak_mib"},
}


def check_csv(filename: str, rows: list) -> None:
    with (DATA / filename).open(encoding="utf-8", newline="") as handle:
        expected = list(csv.DictReader(handle))
    if len(rows) != len(expected):
        raise AssertionError(f"{filename}: row count differs")
    for index, (row, reference) in enumerate(zip(rows, expected), 1):
        values = asdict(row)
        if values.keys() != reference.keys():
            raise AssertionError(f"{filename}: columns differ")
        for field, actual in values.items():
            if field in VARIABLE_FIELDS.get(filename, set()):
                continue
            target = reference[field]
            if isinstance(actual, float):
                matches = isclose(actual, float(target), rel_tol=1e-12, abs_tol=1e-14)
            else:
                matches = ("" if actual is None else str(actual)) == target
            if not matches:
                raise AssertionError(f"{filename}: row {index}, field {field} differs")
    print(f"PASS {filename}: {len(rows)} rows", flush=True)


def check_json(filename: str, actual: object) -> None:
    expected = json.loads((DATA / filename).read_text(encoding="utf-8"))
    normalized = json.loads(json.dumps(actual))
    if normalized != expected:
        raise AssertionError(f"{filename}: exact values differ")
    print(f"PASS {filename}", flush=True)


def check_structural_threshold() -> None:
    scan = structural_threshold_scan
    failures, ties = scan.check_theorem(range(3, 40), 6)
    actual = {
        "kernel_dmax": 4, "kernel_bmax": 2,
        "kernel_failures": scan.check_kernel(4, 2),
        "edge_dmax": 7, "edge_bmax": 4,
        "edge_failures": scan.check_edge_law(7, 4),
        "endpoint_failures": scan.check_zero_recipient_endpoint(range(3, 40), 6),
        "theorem_dmax": 39, "theorem_bmax": 6,
        "theorem_failures": failures,
        "threshold_ties": [list(tie) for tie in ties],
    }
    check_json("structural_threshold_scan.json", actual)


def main() -> int:
    if not __debug__:
        raise RuntimeError("Mathematical checks require assertions; run without -O.")
    started = perf_counter()
    thresholds = [Fraction(1, 2), Fraction(3, 4), Fraction(9, 10)]
    jobs = [
        ("baseline.csv", lambda: experiment.run_baseline([2, 4, 8], [8, 12, 16], 2)),
        ("common_core.csv", lambda: parameter_experiment.run_optimization([8, 16, 32], 2, thresholds)),
        ("common_core_sensitivity.csv", lambda: sensitivity_experiment.run_sensitivity([8, 16, 32], 2, thresholds + [Fraction(99, 100)])),
        ("distribution_distance.csv", lambda: distribution_experiment.run_experiment(2, 8, 2)),
        ("sampler_benchmark.csv", lambda: sampler_benchmark.run_benchmark([4, 8, 16], 16, 500, 20260802)),
        ("mldsa_case.csv", mldsa_case.run_cases),
        ("mldsa_fiber.csv", mldsa_fiber.run_fiber_cases),
        ("mldsa_acvp_key_audit.csv", lambda: mldsa_acvp_audit.audit_acvp_keys(DATA / "nist-acvp-mldsa-keygen-prompt.json", DATA / "nist-acvp-mldsa-keygen-expected.json")),
        ("block_asymptotic.csv", block_asymptotic.run_table),
        ("performance.csv", performance_experiment.run_benchmarks),
    ]
    for filename, compute in jobs:
        print(f"Checking {filename} ...", flush=True)
        check_csv(filename, compute())
    check_json("cross_arbitrary.json", generating_function_experiment.run_certification(4, 6, 40))
    phase = polytope_transfer_phase_scan.run_parameterized_families()
    phase.update(polytope_transfer_phase_scan.run_downset_families())
    check_json("polytope_transfer_phase_scan.json", phase)
    check_structural_threshold()
    # These original exact routines contain their own independent assertions.
    quantitative_rearrangement_experiment.run_local_audit(8, 12)
    global_values = quantitative_rearrangement_experiment.run_global_audit(6, 8)
    if global_values.sharp_formula_mismatches:
        raise AssertionError("Sharp shell constants differ from direct edge minima")
    quantitative_rearrangement_experiment.run_equality_and_boundary_audit()
    structure_experiment.run_studies(structure_experiment.default_studies(), 80)
    for a in range(0, 4):
        for b in range(0, 4):
            if a + b == 0:
                continue
            for shell in range(2, 2 * (a + b) + 1):
                sharp_row(a, b, shell)
    for b in range(1, 9):
        sharp, minimizers = sharp_row(1, b, 2 * (b + 1))
        expected = (
            tuple(sorted((2 * b - 2, 3, 1), reverse=True)),
            tuple(sorted((2 * b - 2, 2, 2), reverse=True)),
        )
        if sharp != 5 or minimizers != [expected]:
            raise AssertionError("Mixed outer-shell formula differs from direct edge enumeration")
    print(f"All reference calculations passed in {perf_counter() - started:.2f} seconds.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
