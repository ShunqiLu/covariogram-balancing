"""Audit the quantitative finite Lee rearrangement theorems exactly."""

from __future__ import annotations

from dataclasses import dataclass

from .majorization import (
    balancing_increment,
    balancing_increment_channels,
    balancing_neighbors,
    sharp_equal_radius_constant,
    lee_shell_partitions,
    lens_shell_stability_audit,
    majorizes,
    parity_interval_count,
    qary_lee_lens_count,
    radial_equality_certificate,
    two_coordinate_lens_count,
    unequal_lee_lens_count,
)


@dataclass(frozen=True)
class LocalAudit:
    comparisons: int
    zero_increments: int
    positive_increments: int
    endpoint_switches: int
    equal_radius_comparisons: int
    near_equal_comparisons: int
    gap_two_parity_boundaries: int


@dataclass(frozen=True)
class GlobalAudit:
    shell_count: int
    edge_count: int
    zero_edges: int
    sharp_formula_mismatches: int
    constants_at_max_radius: tuple[tuple[int, tuple[int, ...]], ...]


@dataclass(frozen=True)
class EqualityAudit:
    unequal_radius_edges: int
    unequal_radius_zero_edges: int
    qary_preboundary_comparisons: int
    qary_counterexample: tuple[int, int, int, int, tuple[int, ...], tuple[int, ...], int, int]


def run_local_audit(max_radius: int, max_coordinate: int) -> LocalAudit:
    comparisons = 0
    zero_increments = 0
    positive_increments = 0
    endpoint_switches = 0
    equal_radius_comparisons = 0
    near_equal_comparisons = 0
    gap_two_parity_boundaries = 0
    for left_radius in range(max_radius + 1):
        for right_radius in range(max_radius + 1):
            for high in range(2, max_coordinate + 1):
                for low in range(high - 1):
                    source = two_coordinate_lens_count(
                        left_radius, right_radius, high, low
                    )
                    target = two_coordinate_lens_count(
                        left_radius, right_radius, high - 1, low + 1
                    )
                    increment = balancing_increment(
                        left_radius, right_radius, high, low
                    )
                    if increment != target - source:
                        raise AssertionError("local parity kernel mismatch")
                    channels = balancing_increment_channels(
                        left_radius, right_radius, high, low
                    )
                    if increment != sum(channels) or any(
                        channel < 0 for channel in channels
                    ):
                        raise AssertionError("invalid parity-channel decomposition")
                    difference = high - low
                    for parity in (0, 1):
                        switch = parity_interval_count(
                            left_radius,
                            right_radius,
                            difference - 2,
                            parity,
                        ) - parity_interval_count(
                            left_radius, right_radius, difference, parity
                        )
                        if switch not in (0, 1):
                            raise AssertionError("endpoint switch is not binary")
                        endpoint_switches += switch
                    comparisons += 1
                    zero_increments += increment == 0
                    positive_increments += increment > 0
                    if left_radius == right_radius:
                        expected = max(
                            0, 2 * left_radius - high - low + 1
                        )
                        if increment != expected:
                            raise AssertionError("equal-radius linear law mismatch")
                        equal_radius_comparisons += 1
                    if abs(left_radius - right_radius) <= 1:
                        denominator = (
                            2
                            if abs(left_radius - right_radius) == 1
                            and difference == 2
                            else 1
                        )
                        expected = max(
                            0,
                            left_radius
                            + right_radius
                            - high
                            - low
                            + 1,
                        ) // denominator
                        if increment != expected:
                            raise AssertionError(
                                "near-equal-radius chamber law mismatch"
                            )
                        near_equal_comparisons += 1
                        gap_two_parity_boundaries += denominator == 2
    return LocalAudit(
        comparisons,
        zero_increments,
        positive_increments,
        endpoint_switches,
        equal_radius_comparisons,
        near_equal_comparisons,
        gap_two_parity_boundaries,
    )


def run_global_audit(max_dimension: int, max_radius: int) -> GlobalAudit:
    shell_count = 0
    edge_count = 0
    zero_edges = 0
    mismatches = 0
    constants_at_max_radius: list[tuple[int, tuple[int, ...]]] = []
    for dimension in range(2, max_dimension + 1):
        final_constants: list[int] = []
        for radius in range(1, max_radius + 1):
            for total_weight in range(2, 2 * radius + 1):
                audit = lens_shell_stability_audit(
                    radius, radius, total_weight, dimension
                )
                expected = sharp_equal_radius_constant(
                    radius, total_weight, dimension
                )
                shell_count += 1
                edge_count += audit.edge_count
                zero_edges += len(audit.zero_edges)
                mismatches += audit.minimum_positive_increment != expected
                if radius == max_radius:
                    final_constants.append(
                        audit.minimum_positive_increment
                        if audit.minimum_positive_increment is not None
                        else 0
                    )
        constants_at_max_radius.append((dimension, tuple(final_constants)))
    return GlobalAudit(
        shell_count,
        edge_count,
        zero_edges,
        mismatches,
        tuple(constants_at_max_radius),
    )


def run_equality_and_boundary_audit() -> EqualityAudit:
    edges = 0
    zero_edges = 0
    for dimension in range(2, 5):
        for total_weight in range(2, 9):
            for source in lee_shell_partitions(total_weight, dimension):
                for target in balancing_neighbors(source):
                    for left_radius in range(7):
                        for right_radius in range(7):
                            increment = unequal_lee_lens_count(
                                left_radius, right_radius, target
                            ) - unequal_lee_lens_count(
                                left_radius, right_radius, source
                            )
                            if increment < 0:
                                raise AssertionError("majorization order reversal")
                            edges += 1
                            zero_edges += increment == 0

    qary_comparisons = 0
    for modulus in range(3, 6):
        cap = modulus // 2
        for dimension in range(2, 4):
            diameter = dimension * cap
            for total_weight in range(diameter + 1):
                partitions = tuple(
                    partition
                    for partition in lee_shell_partitions(total_weight, dimension)
                    if partition[0] <= cap
                )
                for source in partitions:
                    for target in partitions:
                        if source == target or not majorizes(source, target):
                            continue
                        for left_radius in range(diameter + 1):
                            for right_radius in range(diameter + 1):
                                source_count = qary_lee_lens_count(
                                    modulus,
                                    left_radius,
                                    right_radius,
                                    source,
                                )
                                target_count = qary_lee_lens_count(
                                    modulus,
                                    left_radius,
                                    right_radius,
                                    target,
                                )
                                if source_count > target_count:
                                    raise AssertionError(
                                        "unexpected preboundary q-ary reversal"
                                    )
                                qary_comparisons += 1

    counterexample = (6, 2, 1, 3, (3, 1), (2, 2), 3, 2)
    modulus, dimension, left_radius, right_radius, source, target, source_count, target_count = counterexample
    if qary_lee_lens_count(
        modulus, left_radius, right_radius, source
    ) != source_count or qary_lee_lens_count(
        modulus, left_radius, right_radius, target
    ) != target_count:
        raise AssertionError("q-ary counterexample changed")

    equality_kernel = ((1, 1, 1),)
    equality = radial_equality_certificate(
        equality_kernel, (2, 0), (1, 1)
    )
    if not equality.is_equality:
        raise AssertionError("radial equality witness mismatch")

    return EqualityAudit(
        edges,
        zero_edges,
        qary_comparisons,
        counterexample,
    )
