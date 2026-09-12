"""Exact multi-threshold, multi-dimensional common-support sensitivity data.

The scale for each (dimension, threshold) pair is the first scale at which the
cube reaches the threshold.  Every family is then evaluated at that identical
integer scale.  This avoids an unproved monotonicity assumption for hybrid
ratios while adding an exact 0.99 sensitivity layer and a three-metric Pareto
audit.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction
from math import sqrt
from typing import Sequence

from .fswa import Family, common_core_metrics
from .parameter_experiment import optimize_family

FAMILIES: tuple[Family, ...] = (
    "cube",
    "cross_polytope",
    "hexagon_blocks",
    "hybrid_full",
    "hybrid_blocks_4",
    "hybrid_blocks_8",
)


@dataclass(frozen=True)
class SensitivityRow:
    dimension: int
    secret_l1_radius: int
    anchor_threshold: str
    cube_first_feasible_scale: int
    family: str
    acceptance_exact: str
    acceptance: float
    reciprocal_acceptance: float
    target_count: int
    target_support_log_cardinality: int
    target_coordinate_box_upper_bound: int
    target_max_l2_squared: int
    target_max_l2: float
    pareto_optimal: bool


def _valid(family: Family, dimension: int) -> bool:
    if family == "hexagon_blocks":
        return dimension % 2 == 0
    if family == "hybrid_blocks_4":
        return dimension % 4 == 0
    if family == "hybrid_blocks_8":
        return dimension % 8 == 0
    return True


def _dominates(left: SensitivityRow, right: SensitivityRow) -> bool:
    weak = (
        Fraction(left.acceptance_exact) >= Fraction(right.acceptance_exact)
        and left.target_max_l2_squared <= right.target_max_l2_squared
        and left.target_support_log_cardinality
        <= right.target_support_log_cardinality
    )
    strict = (
        Fraction(left.acceptance_exact) > Fraction(right.acceptance_exact)
        or left.target_max_l2_squared < right.target_max_l2_squared
        or left.target_support_log_cardinality
        < right.target_support_log_cardinality
    )
    return weak and strict


def run_sensitivity(
    dimensions: Sequence[int],
    secret_l1_radius: int,
    thresholds: Sequence[Fraction],
) -> list[SensitivityRow]:
    rows: list[SensitivityRow] = []
    for dimension in dimensions:
        for threshold in thresholds:
            anchor = optimize_family(
                "cube", dimension, secret_l1_radius, [threshold]
            )[0].source_scale
            group: list[SensitivityRow] = []
            for family in FAMILIES:
                if not _valid(family, dimension):
                    continue
                metrics = common_core_metrics(
                    family, dimension, anchor, secret_l1_radius
                )
                reciprocal = Fraction(
                    metrics.source_count, metrics.target_count
                )
                target_coordinate_radius = max(anchor - secret_l1_radius, 0)
                group.append(
                    SensitivityRow(
                        dimension=dimension,
                        secret_l1_radius=secret_l1_radius,
                        anchor_threshold=(
                            f"{threshold.numerator}/{threshold.denominator}"
                        ),
                        cube_first_feasible_scale=anchor,
                        family=family,
                        acceptance_exact=(
                            f"{metrics.acceptance.numerator}/"
                            f"{metrics.acceptance.denominator}"
                        ),
                        acceptance=float(metrics.acceptance),
                        reciprocal_acceptance=float(reciprocal),
                        target_count=metrics.target_count,
                        target_support_log_cardinality=(
                            metrics.target_count - 1
                        ).bit_length(),
                        target_coordinate_box_upper_bound=(
                            dimension
                            * (2 * target_coordinate_radius).bit_length()
                        ),
                        target_max_l2_squared=metrics.target_max_l2_squared,
                        target_max_l2=sqrt(metrics.target_max_l2_squared),
                        pareto_optimal=False,
                    )
                )
            group = [
                replace(
                    row,
                    pareto_optimal=not any(
                        _dominates(other, row) for other in group if other is not row
                    ),
                )
                for row in group
            ]
            rows.extend(group)
    return rows
