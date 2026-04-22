"""
src/mapq.py — Empirical mapping quality estimation.

Mapping quality (MAPQ) is a Phred-scaled probability that the mapping is
incorrect:  MAPQ = -10 * log10(P_wrong).

We use an empirical formula based on:
  - best chain score
  - second-best chain score (from secondary chains)
  - number of anchors in the best chain

This is a simplified version of Minimap2's MAPQ calculation.

NOTE (v1 approximation):
  Minimap2 uses a more complex formula involving:
    - primary vs secondary chain score ratio
    - fraction of query bases covered
    - whether the chain is near-unique
  The formula here is intentionally simplified for clarity and correctness.
  Replace this module with a more faithful implementation for production use.
"""

from __future__ import annotations

import math

from src.chaining import Chain


MAX_MAPQ = 60


def estimate_mapq(
    best_chain: Chain,
    second_best: Chain | None,
    n_anchors: int,
) -> int:
    """Compute a Phred-scaled mapping quality.

    Parameters
    ----------
    best_chain:
        The primary chain for this read.
    second_best:
        The best secondary chain (or None if no secondary chain exists).
    n_anchors:
        Number of anchors in the best chain.

    Returns
    -------
    Integer MAPQ in [0, 60].
    """
    if best_chain.score <= 0:
        return 0

    if second_best is None or second_best.score <= 0:
        # No competition — high confidence, capped at MAX_MAPQ
        # Still scale slightly by anchor count
        raw = 40.0 + min(n_anchors, 20)
    else:
        # Score ratio: higher ratio = higher confidence
        ratio = second_best.score / best_chain.score
        # ratio ≈ 0 → unique hit → high MAPQ
        # ratio ≈ 1 → ambiguous   → low MAPQ
        if ratio >= 1.0:
            return 0
        # Convert to Phred: MAPQ = -10 * log10(ratio^n_anchors_factor)
        anchor_factor = min(n_anchors / 10.0, 3.0)
        raw = -10.0 * math.log10(ratio) * anchor_factor

    return min(MAX_MAPQ, max(0, int(round(raw))))


def assign_mapq(chains: list[Chain]) -> None:
    """Assign MAPQ scores to all chains in a read's chain list.

    Modifies chains in-place.

    Only the best primary chain receives a meaningful MAPQ.
    Secondary chains receive MAPQ = 0 (following SAM convention).
    """
    primary_chains = [c for c in chains if c.is_primary]
    secondary_chains = [c for c in chains if not c.is_primary]

    if not primary_chains:
        return

    best = primary_chains[0]
    second_best = secondary_chains[0] if secondary_chains else None

    best.mapq = estimate_mapq(best, second_best, best.n_anchors)

    # Additional primary chains (rare) get lower MAPQ
    for c in primary_chains[1:]:
        c.mapq = max(0, best.mapq - 10)

    # Secondary chains
    for c in secondary_chains:
        c.mapq = 0
