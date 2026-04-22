"""
src/anchors.py — Anchor generation from filtered seed hits.

An anchor is a triple (x, y, w) where:
    x = reference start position of the seed
    y = query start position of the seed
    w = seed span (k-mer length)

Anchors are sorted by (x, y) for the chaining DP.
"""

from __future__ import annotations

from dataclasses import dataclass

from src.seed_lookup import SeedHit


# ---------------------------------------------------------------------------
# Data types
# ---------------------------------------------------------------------------

@dataclass
class Anchor:
    """A single collinear seed anchor.

    Attributes
    ----------
    ref_pos (x):
        0-based reference start position.
    query_pos (y):
        0-based query start position.
    span (w):
        k-mer length (seed width on both axes).
    seed_idx:
        Index into the original SeedHit list (for traceability).
    """

    ref_pos: int     # x
    query_pos: int   # y
    span: int        # w
    seed_idx: int = 0

    @property
    def ref_end(self) -> int:
        return self.ref_pos + self.span

    @property
    def query_end(self) -> int:
        return self.query_pos + self.span


# ---------------------------------------------------------------------------
# Anchor generation
# ---------------------------------------------------------------------------

def build_anchors(seeds: list[SeedHit]) -> list[Anchor]:
    """Convert filtered seed hits into sorted anchor objects.

    Each seed hit becomes exactly one anchor.
    Anchors are sorted by (ref_pos, query_pos) as required by the chaining DP.

    Parameters
    ----------
    seeds:
        Filtered seed hits from seed_lookup.

    Returns
    -------
    List of Anchor objects, sorted by (ref_pos, query_pos).
    """
    anchors: list[Anchor] = []
    for idx, s in enumerate(seeds):
        anchors.append(
            Anchor(
                ref_pos=s.ref_pos,
                query_pos=s.query_pos,
                span=s.kmer_len,
                seed_idx=idx,
            )
        )

    # Sort by reference coordinate first, then query coordinate
    anchors.sort(key=lambda a: (a.ref_pos, a.query_pos))
    return anchors
