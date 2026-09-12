"""Probe fixed-shift Ehrhart structure using exact finite differences."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Sequence

from .counts import (
    cross_polytope_overlap_count,
    cube_overlap_count,
    hexagon_overlap_count,
    hybrid_lattice_count,
)
from .polytope import rational_half_square, rational_octagon
from .quasipolynomial import QuasiPolynomialCandidate, discover_from_counter


@dataclass(frozen=True)
class Study:
    name: str
    family: str
    dimension: int
    shift: tuple[int, ...]
    counter: Callable[[int], int]




def default_studies() -> list[Study]:
    half_square = rational_half_square()
    octagon = rational_octagon()
    return [
        Study("cube_n4_axis2", "cube", 4, (2, 0, 0, 0),
              lambda t: cube_overlap_count(t, (2, 0, 0, 0))),
        Study("cube_n4_split11", "cube", 4, (1, 1, 0, 0),
              lambda t: cube_overlap_count(t, (1, 1, 0, 0))),
        Study("cross_n2_axis2", "cross_polytope", 2, (2, 0),
              lambda t: cross_polytope_overlap_count(t, (2, 0))),
        Study("cross_n2_split11", "cross_polytope", 2, (1, 1),
              lambda t: cross_polytope_overlap_count(t, (1, 1))),
        Study("cross_n4_axis2", "cross_polytope", 4, (2, 0, 0, 0),
              lambda t: cross_polytope_overlap_count(t, (2, 0, 0, 0))),
        Study("cross_n4_split11", "cross_polytope", 4, (1, 1, 0, 0),
              lambda t: cross_polytope_overlap_count(t, (1, 1, 0, 0))),
        Study("hex_n2_axis2", "hexagon", 2, (2, 0),
              lambda t: hexagon_overlap_count(t, (2, 0))),
        Study("hex_n2_diagonal11", "hexagon", 2, (1, 1),
              lambda t: hexagon_overlap_count(t, (1, 1))),
        Study("hex_n2_root11", "hexagon", 2, (1, -1),
              lambda t: hexagon_overlap_count(t, (1, -1))),
        Study("rational_half_square_axis1", "rational_half_square", 2, (1, 0),
              lambda t: half_square.overlap_count(t, (1, 0))),
        Study("rational_octagon_axis1", "rational_octagon", 2, (1, 0),
              lambda t: octagon.overlap_count(t, (1, 0))),
        Study("hybrid_H_n4_count", "hybrid_H", 4, (0, 0, 0, 0),
              lambda t: hybrid_lattice_count(t, 4)),
        Study("hybrid_H_n2_irrational_count", "hybrid_H_irrational", 2,
              (0, 0), lambda t: hybrid_lattice_count(t, 2)),
    ]


def run_studies(
    studies: Sequence[Study], checked_through: int
) -> list[tuple[Study, QuasiPolynomialCandidate | None]]:
    results = []
    for study in studies:
        candidate, _ = discover_from_counter(
            study.counter, degree=study.dimension, checked_through=checked_through
        )
        results.append((study, candidate))
    return results
