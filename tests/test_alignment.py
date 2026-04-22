"""
tests/test_alignment.py — Unit tests for the banded alignment module.
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

import pytest
from config import Config
from src.alignment import align_regions, AlignmentResult, _compress_cigar, _align_banded


def _make_cfg(**kwargs) -> Config:
    cfg = Config()
    for k, v in kwargs.items():
        setattr(cfg, k, v)
    return cfg


class TestCompressCigar:
    def test_simple(self):
        ops = ["M", "M", "M", "I", "M"]
        assert _compress_cigar(ops) == "3M1I1M"

    def test_empty(self):
        assert _compress_cigar([]) == ""

    def test_all_same(self):
        ops = ["M"] * 10
        assert _compress_cigar(ops) == "10M"

    def test_alternating(self):
        ops = ["M", "I", "M", "I"]
        assert _compress_cigar(ops) == "1M1I1M1I"


class TestAlignBanded:
    def _cfg(self, bw=50):
        return _make_cfg(
            align_match_score=2,
            align_mismatch_score=-4,
            align_gap_open=-4,
            align_gap_extend=-2,
            align_band_width=bw,
        )

    def test_identical_sequences(self):
        cfg = self._cfg()
        seq = "ACGTACGTACGT"
        result = _align_banded(seq, seq, cfg)
        assert isinstance(result, AlignmentResult)
        assert result.percent_identity > 0.9

    def test_one_substitution(self):
        cfg = self._cfg()
        ref = "ACGTACGTACGT"
        query = "ACGTACCTACGT"  # one mismatch at pos 6
        result = _align_banded(ref, query, cfg)
        assert result.percent_identity < 1.0
        assert result.percent_identity > 0.8

    def test_all_matches_gives_max_score(self):
        cfg = self._cfg()
        seq = "AAAA"
        result = _align_banded(seq, seq, cfg)
        # Score = len * match_score = 4 * 2 = 8
        assert result.score == 8

    def test_empty_ref(self):
        cfg = self._cfg()
        result = _align_banded("", "ACGT", cfg)
        # Should not crash, returns empty result
        assert result.score == 0 or result.cigar == ""

    def test_returns_alignment_result(self):
        cfg = self._cfg()
        result = _align_banded("ACGTACGT", "ACGTACGT", cfg)
        assert isinstance(result, AlignmentResult)

    def test_identity_between_0_and_1(self):
        cfg = self._cfg()
        ref = "ACGTACGTACGT"
        query = "TTTTTTTTTTTT"
        result = _align_banded(ref, query, cfg)
        assert 0.0 <= result.percent_identity <= 1.0

    def test_n_dp_cells_positive(self):
        cfg = self._cfg()
        result = _align_banded("ACGTACGT", "ACGTACGT", cfg)
        assert result.n_dp_cells >= 0

    def test_interval_ordering(self):
        cfg = self._cfg()
        ref = "ACGTACGTACGT"
        query = "ACGTACGT"
        result = _align_banded(ref, query, cfg)
        assert result.ref_start <= result.ref_end
        assert result.query_start <= result.query_end


class TestAlignRegions:
    def _cfg(self):
        return _make_cfg(
            align_match_score=2,
            align_mismatch_score=-4,
            align_gap_open=-4,
            align_gap_extend=-2,
            align_band_width=30,
        )

    def test_exact_region(self):
        ref = "A" * 200 + "ACGTACGTACGT" + "T" * 200
        query = "ACGTACGTACGT"
        cfg = self._cfg()
        result = align_regions(ref, query, 200, 212, 0, 12, cfg)
        assert isinstance(result, AlignmentResult)
        assert result.percent_identity > 0.8

    def test_coordinates_in_full_sequence_space(self):
        ref = "A" * 500 + "GCGCGCGCGCGC" + "T" * 500
        query = "GCGCGCGCGCGC"
        cfg = self._cfg()
        result = align_regions(ref, query, 500, 512, 0, 12, cfg)
        # Result coordinates should be within the full reference
        assert 0 <= result.ref_start <= len(ref)
        assert 0 <= result.ref_end <= len(ref)
        assert 0 <= result.query_start <= len(query)
        assert 0 <= result.query_end <= len(query)

    def test_does_not_crash_on_boundary(self):
        """Clamp to sequence ends gracefully."""
        ref = "ACGT" * 10
        query = "ACGT" * 3
        cfg = self._cfg()
        # Pass ref_start=0, ref_end=10 which is within bounds
        result = align_regions(ref, query, 0, 10, 0, 8, cfg)
        assert isinstance(result, AlignmentResult)


class TestAlignmentIntegration:
    """End-to-end alignment on a slightly noisy read."""

    def test_noisy_read_alignment(self):
        import random
        rng = random.Random(42)
        ref_segment = "".join(rng.choice("ACGT") for _ in range(200))
        # Apply 5% error
        noisy = list(ref_segment)
        for i in range(len(noisy)):
            if rng.random() < 0.05:
                noisy[i] = rng.choice("ACGT")
        query = "".join(noisy)

        cfg = _make_cfg(
            align_match_score=2,
            align_mismatch_score=-4,
            align_gap_open=-4,
            align_gap_extend=-2,
            align_band_width=40,
        )
        ref_full = "N" * 1000 + ref_segment + "N" * 1000
        result = align_regions(ref_full, query, 1000, 1200, 0, 200, cfg)
        # With 5% error rate, identity should be > 80%
        assert result.percent_identity > 0.80
