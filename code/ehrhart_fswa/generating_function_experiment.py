"""Certify arbitrary-shift cross-polytope generating functions."""

from __future__ import annotations

from typing import Iterator

from .counts import cross_polytope_overlap_count
from .generating_functions import cross_lens_generating_function


def integer_partitions_at_most(total: int, length: int) -> Iterator[tuple[int, ...]]:
    """Yield nonincreasing nonnegative partitions of size at most ``total``."""

    def recurse(
        prefix: list[int], maximum: int, remaining: int
    ) -> Iterator[tuple[int, ...]]:
        if len(prefix) == length:
            yield tuple(prefix)
            return
        for value in range(min(maximum, remaining), -1, -1):
            prefix.append(value)
            yield from recurse(prefix, value, remaining - value)
            prefix.pop()

    yield from recurse([], total, total)


def run_certification(
    dimension: int, max_shift_l1: int, checked_through: int
) -> list[dict[str, object]]:
    records = []
    for shift in integer_partitions_at_most(max_shift_l1, dimension):
        generating_function = cross_lens_generating_function(shift)
        for radius in range(checked_through + 1):
            exact = cross_polytope_overlap_count(radius, shift)
            generated = generating_function.rectangle_sum(radius)
            if exact != generated:
                raise AssertionError(
                    f"generating-function mismatch for u={shift}, t={radius}: "
                    f"{generated} != {exact}"
                )
        records.append(
            {
                "dimension": dimension,
                "shift_partition": list(shift),
                "shift_l1": sum(shift),
                "denominator": f"(1-X*Y)^{dimension}",
                "numerator_terms": [
                    list(term) for term in generating_function.numerator_terms
                ],
                "overlap_formula": generating_function.eventual_binomial_formula(),
                "checked_t_min": 0,
                "checked_t_max": checked_through,
            }
        )
    return records
