"""Deterministic wall-time and Python-heap measurements for exact routines."""

from __future__ import annotations

import tracemalloc
from dataclasses import dataclass
from time import perf_counter
from typing import Callable

from .counts import (
    cross_polytope_overlap_count,
    hybrid_l1_radius,
    truncated_l1_lattice_count,
)
from .polytope import rational_octagon
from .samplers import rank_truncated_l1, unrank_truncated_l1


@dataclass(frozen=True)
class PerformanceRow:
    operation: str
    parameters: str
    exact_result_digest: str
    wall_seconds: float
    python_peak_mib: float
    arithmetic_complexity: str
    notes: str








def _measure(
    operation: str,
    parameters: str,
    function: Callable[[], int],
    complexity: str,
    notes: str,
) -> PerformanceRow:
    tracemalloc.start()
    started = perf_counter()
    result = function()
    elapsed = perf_counter() - started
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    # A short exact fingerprint makes silent changes visible without flooding
    # the table with thousand-digit counts.
    digest = f"digits={len(str(abs(result)))},mod2^64={result % (1 << 64)}"
    return PerformanceRow(
        operation,
        parameters,
        digest,
        elapsed,
        peak / (1024 * 1024),
        complexity,
        notes,
    )


def run_benchmarks() -> list[PerformanceRow]:
    octagon = rational_octagon()

    def rank_roundtrips() -> int:
        total = truncated_l1_lattice_count(16, 16, 64)
        checksum = 0
        for index in range(64):
            rank = (index * (total - 1)) // 63
            point = unrank_truncated_l1(rank, 16, 16, 64)
            recovered = rank_truncated_l1(point, 16, 64)
            if recovered != rank:
                raise AssertionError("rank/unrank mismatch")
            checksum ^= recovered
        return checksum

    return [
        _measure(
            "cross-overlap bivariate DP",
            "d=4,t=40,u=(6,0,0,0)",
            lambda: cross_polytope_overlap_count(40, (6, 0, 0, 0)),
            "O(d t^3) naive sparse-truncated arithmetic; O(t^2) states",
            "exact Python integers; signed-permutation canonical cache",
        ),
        _measure(
            "truncated-l1 count",
            "d=32,B=608,L=floor(608*sqrt(32))",
            lambda: truncated_l1_lattice_count(608, 32, hybrid_l1_radius(608, 32)),
            "O(d L) arithmetic and O(L) coefficient storage",
            "sliding-window univariate DP",
        ),
        _measure(
            "generic rational H-enumeration",
            "rational octagon,d=2,t=80,u=(1,0)",
            lambda: octagon.overlap_count(80, (1, 0)),
            "O((2t+1)^d * number_of_facets)",
            "independent low-dimensional reference enumerator",
        ),
        _measure(
            "rank/unrank round trips",
            "64 deterministic ranks,d=16,B=16,L=64",
            rank_roundtrips,
            "O(samples*d*B) completion-count queries after DP caching",
            "reference implementation; no constant-time claim",
        ),
    ]
