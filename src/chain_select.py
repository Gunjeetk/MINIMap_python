"""
src/chain_select.py — Primary / secondary chain selection.

A chain is marked as secondary if it overlaps an already-accepted (primary)
chain on the query by >= secondary_overlap_fraction of the shorter chain's
query span.

This mirrors Minimap2's approach to suppressing secondary alignments.
"""

from __future__ import annotations

from config import Config
from src.chaining import Chain


def select_primary_secondary(
    chains: list[Chain],
    cfg: Config,
) -> list[Chain]:
    """Mark chains as primary or secondary based on query-coordinate overlap.

    Parameters
    ----------
    chains:
        Chains sorted by descending score (best first).
    cfg:
        Config (provides secondary_overlap_fraction).

    Returns
    -------
    The same chain list with is_primary set appropriately.
    """
    threshold = cfg.secondary_overlap_fraction
    accepted: list[Chain] = []

    for chain in chains:
        is_secondary = False
        for primary in accepted:
            overlap = _query_overlap(chain, primary)
            shorter_span = min(chain.span_query(), primary.span_query())
            if shorter_span > 0 and overlap / shorter_span >= threshold:
                is_secondary = True
                break
        chain.is_primary = not is_secondary
        if not is_secondary:
            accepted.append(chain)

    return chains


def _query_overlap(a: Chain, b: Chain) -> int:
    """Compute the overlap length between two chains on the query coordinate."""
    lo = max(a.query_start, b.query_start)
    hi = min(a.query_end, b.query_end)
    return max(0, hi - lo)
