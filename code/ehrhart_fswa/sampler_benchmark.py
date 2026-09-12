"""Benchmark exact reference samplers on one CPU."""

from __future__ import annotations

from dataclasses import dataclass
from math import log2
from random import Random
from statistics import mean, median
from time import perf_counter_ns
from typing import Callable, Sequence

from .counts import (
    cross_polytope_lattice_count,
    cube_lattice_count,
    hybrid_l1_radius,
    hybrid_lattice_count,
)
from .samplers import sample_truncated_l1


@dataclass(frozen=True)
class SamplerRow:
    family: str
    dimension: int
    scale: int
    lattice_point_count: int
    entropy_bits: float
    samples: int
    mean_microseconds: float
    median_microseconds: float
    p95_microseconds: float
    constant_time_claim: bool


def _percentile(values: list[float], fraction: float) -> float:
    ordered = sorted(values)
    return ordered[min(int(fraction * len(ordered)), len(ordered) - 1)]


def _benchmark(
    family: str,
    dimension: int,
    scale: int,
    point_count: int,
    sampler: Callable[[], tuple[int, ...]],
    samples: int,
) -> SamplerRow:
    timings = []
    for _ in range(samples):
        started = perf_counter_ns()
        point = sampler()
        elapsed = perf_counter_ns() - started
        if len(point) != dimension:
            raise AssertionError("sampler returned the wrong dimension")
        timings.append(elapsed / 1_000)
    return SamplerRow(
        family=family,
        dimension=dimension,
        scale=scale,
        lattice_point_count=point_count,
        entropy_bits=log2(point_count),
        samples=samples,
        mean_microseconds=mean(timings),
        median_microseconds=median(timings),
        p95_microseconds=_percentile(timings, 0.95),
        constant_time_claim=False,
    )


def run_benchmark(
    dimensions: Sequence[int], scale: int, samples: int, seed: int
) -> list[SamplerRow]:
    rng = Random(seed)
    rows = []
    for dimension in dimensions:

        def sample_cube(dimension: int = dimension) -> tuple[int, ...]:
            return tuple(rng.randint(-scale, scale) for _ in range(dimension))

        cube_count = cube_lattice_count(scale, dimension)
        rows.append(
            _benchmark(
                "cube",
                dimension,
                scale,
                cube_count,
                sample_cube,
                samples,
            )
        )

        cross_count = cross_polytope_lattice_count(scale, dimension)

        def sample_cross(dimension: int = dimension) -> tuple[int, ...]:
            return sample_truncated_l1(rng, scale, dimension, scale)

        rows.append(
            _benchmark(
                "cross_polytope_rank",
                dimension,
                scale,
                cross_count,
                sample_cross,
                samples,
            )
        )

        hybrid_l1 = hybrid_l1_radius(scale, dimension)
        hybrid_count = hybrid_lattice_count(scale, dimension)

        def sample_hybrid(
            dimension: int = dimension, hybrid_l1: int = hybrid_l1
        ) -> tuple[int, ...]:
            return sample_truncated_l1(rng, scale, dimension, hybrid_l1)

        rows.append(
            _benchmark(
                "hybrid_H_rank",
                dimension,
                scale,
                hybrid_count,
                sample_hybrid,
                samples,
            )
        )
    return rows
