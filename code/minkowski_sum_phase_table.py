"""Sharp transfer-edge tables for K_{alpha,beta}=alpha C_3+beta B_infinity^3.

Compute the exact minimum transfer increment and all minimizing edge orbits
on each fully active L1 shell in dimension three.
"""

from __future__ import annotations


from polytope_transfer_phase_scan import (
    cross_covariogram,
    l1_plus_linf,
    transfer_edges,
)


def sharp_row(a: int, b: int, shell: int) -> tuple[int, list[tuple[tuple[int, ...], tuple[int, ...]]]]:
    body = l1_plus_linf(3, a, b)
    weighted = []
    for source, target in transfer_edges(shell, 3):
        old = cross_covariogram(body.points, body.points, source)
        new = cross_covariogram(body.points, body.points, target)
        weighted.append((new - old, source, target))
    sharp = min(weight for weight, _, _ in weighted)
    minimizers = [(source, target) for weight, source, target in weighted if weight == sharp]
    return sharp, minimizers
