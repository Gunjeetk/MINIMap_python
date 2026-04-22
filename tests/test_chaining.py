"""
tests/test_chaining.py — Unit tests for chaining DP and chain selection.

Includes handcrafted anchor sets with known expected outcomes.
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

import pytest
from config import Config
from src.anchors import Anchor, build_anchors
from src.chaining import Chain, chain_anchors
from src.chain_select import select_primary_secondary
from src.seed_lookup import SeedHit


def _make_cfg(**kwargs) -> Config:
    cfg = Config()
    for k, v in kwargs.items():
        setattr(cfg, k, v)
    return cfg


def _make_anchor(ref_pos: int, query_pos: int, span: int = 15) -> Anchor:
    return Anchor(ref_pos=ref_pos, query_pos=query_pos, span=span)


class TestChainAnchors:
    """Handcrafted anchor sets."""

    def test_empty_anchors(self):
        cfg = _make_cfg(chain_min_score=0, chain_min_anchors=1)
        chains, checks = chain_anchors([], cfg)
        assert chains == []
        assert checks == 0

    def test_single_anchor_no_chain(self):
        # Single anchor: score = span = 15, but chain_min_anchors=3 by default
        cfg = _make_cfg(chain_min_score=0, chain_min_anchors=3)
        anchors = [_make_anchor(100, 50, span=15)]
        chains, _ = chain_anchors(anchors, cfg)
        assert chains == []  # below min_anchors

    def test_single_anchor_chain_if_min_anchors_1(self):
        cfg = _make_cfg(chain_min_score=0, chain_min_anchors=1)
        anchors = [_make_anchor(100, 50, span=15)]
        chains, _ = chain_anchors(anchors, cfg)
        assert len(chains) == 1
        assert chains[0].score >= 15

    def test_collinear_anchors_form_one_chain(self):
        """Three anchors on the same diagonal should produce one chain."""
        cfg = _make_cfg(
            chain_min_score=0,
            chain_min_anchors=2,
            chain_max_ref_gap=100_000,
            chain_max_query_gap=100_000,
            chain_max_predecessors=50,
        )
        # Diagonal: ref_pos - query_pos = 1000
        anchors = [
            _make_anchor(1000, 0),
            _make_anchor(1100, 100),
            _make_anchor(1200, 200),
        ]
        chains, _ = chain_anchors(anchors, cfg)
        assert len(chains) >= 1
        best = chains[0]
        # The best chain should contain all three anchors
        assert best.n_anchors == 3

    def test_chain_score_increases_with_more_anchors(self):
        """More collinear anchors → higher chain score."""
        cfg = _make_cfg(chain_min_score=0, chain_min_anchors=1,
                        chain_max_ref_gap=100_000, chain_max_query_gap=100_000)
        short_anchors = [_make_anchor(1000 + i * 100, i * 100) for i in range(3)]
        long_anchors = [_make_anchor(1000 + i * 100, i * 100) for i in range(6)]

        chains_short, _ = chain_anchors(short_anchors, cfg)
        chains_long, _ = chain_anchors(long_anchors, cfg)

        if chains_short and chains_long:
            assert chains_long[0].score >= chains_short[0].score

    def test_anti_collinear_anchors_not_chained(self):
        """Anchors where query order is reversed should NOT be chained together."""
        cfg = _make_cfg(chain_min_score=0, chain_min_anchors=1,
                        chain_max_ref_gap=100_000, chain_max_query_gap=100_000)
        # ref increases, query decreases — not collinear
        anchors = [
            _make_anchor(1000, 300),
            _make_anchor(1100, 200),
            _make_anchor(1200, 100),
        ]
        chains, _ = chain_anchors(anchors, cfg)
        # No chain should contain all 3 anchors
        for c in chains:
            assert c.n_anchors < 3

    def test_two_independent_chains(self):
        """Two well-separated anchor groups should produce two chains."""
        cfg = _make_cfg(
            chain_min_score=0,
            chain_min_anchors=2,
            chain_max_ref_gap=10_000,
            chain_max_query_gap=10_000,
            chain_max_predecessors=50,
        )
        # Group A: ref ~1000, query ~0
        # Group B: ref ~5_000_000, query ~0 (far away — no inter-group chaining)
        group_a = [_make_anchor(1000 + i * 100, i * 100) for i in range(4)]
        group_b = [_make_anchor(5_000_000 + i * 100, i * 100) for i in range(4)]

        anchors = sorted(group_a + group_b, key=lambda a: (a.ref_pos, a.query_pos))
        chains, _ = chain_anchors(anchors, cfg)
        # Should have at least 2 distinct chains
        assert len(chains) >= 2

    def test_chains_sorted_by_descending_score(self):
        cfg = _make_cfg(chain_min_score=0, chain_min_anchors=1,
                        chain_max_ref_gap=100_000, chain_max_query_gap=100_000)
        anchors = [_make_anchor(1000 + i * 100, i * 100) for i in range(5)]
        chains, _ = chain_anchors(anchors, cfg)
        scores = [c.score for c in chains]
        assert scores == sorted(scores, reverse=True)

    def test_chain_intervals_are_valid(self):
        cfg = _make_cfg(chain_min_score=0, chain_min_anchors=2,
                        chain_max_ref_gap=100_000, chain_max_query_gap=100_000)
        anchors = [_make_anchor(1000 + i * 100, i * 100) for i in range(5)]
        chains, _ = chain_anchors(anchors, cfg)
        for c in chains:
            assert c.ref_start <= c.ref_end
            assert c.query_start <= c.query_end
            assert c.ref_start >= 0
            assert c.query_start >= 0

    def test_min_score_filter(self):
        cfg = _make_cfg(chain_min_score=1_000_000, chain_min_anchors=1)
        anchors = [_make_anchor(1000, 0)]
        chains, _ = chain_anchors(anchors, cfg)
        # Score ≈ 15 << 1_000_000 threshold
        assert chains == []

    def test_predecessor_checks_counted(self):
        cfg = _make_cfg(chain_min_score=0, chain_min_anchors=1,
                        chain_max_predecessors=50)
        anchors = [_make_anchor(i * 100, i * 100) for i in range(10)]
        _, checks = chain_anchors(anchors, cfg)
        assert checks > 0


class TestChainSelection:
    def _make_chain(self, score, q_start, q_end) -> Chain:
        return Chain(
            score=score,
            ref_start=0, ref_end=1000,
            query_start=q_start, query_end=q_end,
            n_anchors=5,
            is_primary=True,
        )

    def test_best_chain_is_primary(self):
        cfg = _make_cfg(secondary_overlap_fraction=0.5)
        chains = [
            self._make_chain(100, 0, 1000),
            self._make_chain(50, 0, 1000),
        ]
        # Sort by score descending (as chain_anchors would return)
        chains.sort(key=lambda c: -c.score)
        result = select_primary_secondary(chains, cfg)
        assert result[0].is_primary is True

    def test_overlapping_secondary_marked(self):
        cfg = _make_cfg(secondary_overlap_fraction=0.5)
        # Chain B completely overlaps chain A
        chain_a = self._make_chain(100, 0, 1000)
        chain_b = self._make_chain(50, 0, 1000)
        chains = [chain_a, chain_b]
        result = select_primary_secondary(chains, cfg)
        assert result[0].is_primary is True
        assert result[1].is_primary is False

    def test_non_overlapping_both_primary(self):
        cfg = _make_cfg(secondary_overlap_fraction=0.5)
        chain_a = self._make_chain(100, 0, 500)
        chain_b = self._make_chain(80, 6000, 8000)
        chains = [chain_a, chain_b]
        result = select_primary_secondary(chains, cfg)
        assert result[0].is_primary is True
        assert result[1].is_primary is True

    def test_partial_overlap_below_threshold_is_primary(self):
        cfg = _make_cfg(secondary_overlap_fraction=0.5)
        # Chain B: [800, 1800], Chain A: [0, 1000]
        # Overlap = [800, 1000] = 200
        # Shorter chain span = 1000, overlap/span = 0.2 < 0.5 → primary
        chain_a = self._make_chain(100, 0, 1000)
        chain_b = self._make_chain(80, 800, 1800)
        chains = [chain_a, chain_b]
        result = select_primary_secondary(chains, cfg)
        assert result[1].is_primary is True
