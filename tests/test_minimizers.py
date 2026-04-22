"""
tests/test_minimizers.py — Unit tests for src/minimizers.py
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

import pytest
from src.minimizers import extract_minimizers, count_minimizer_frequency
from src.encoding import encode_kmer, canonical_kmer


class TestExtractMinimizers:
    """Handcrafted cases for minimizer extraction."""

    def test_empty_sequence(self):
        result = extract_minimizers("", k=4, w=3)
        assert result == []

    def test_sequence_too_short(self):
        # Need at least k + w - 1 bases
        result = extract_minimizers("ACGT", k=4, w=3)
        # k + w - 1 = 6, sequence length 4 < 6
        assert result == []

    def test_single_window(self):
        # k=3, w=2 → need at least 4 bases
        # Two k-mers: ACG at pos 0, CGT at pos 1
        # Window = [ACG, CGT], minimizer = smaller canonical
        result = extract_minimizers("ACGT", k=3, w=2)
        assert len(result) >= 1
        # All returned positions must be valid
        for m in result:
            assert 0 <= m.position <= 1

    def test_minimizer_positions_are_sorted(self):
        seq = "ACGTACGTACGTACGT"
        result = extract_minimizers(seq, k=4, w=3)
        positions = [m.position for m in result]
        assert positions == sorted(positions)

    def test_no_duplicate_consecutive_positions(self):
        """Consecutive minimizers should not repeat the same position."""
        seq = "ACGTACGTACGTACGTACGT"
        result = extract_minimizers(seq, k=4, w=3)
        positions = [m.position for m in result]
        for i in range(1, len(positions)):
            assert positions[i] != positions[i - 1], (
                f"Duplicate consecutive position {positions[i]} at index {i}"
            )

    def test_all_same_bases(self):
        # All A — only one distinct minimizer
        seq = "A" * 30
        result = extract_minimizers(seq, k=4, w=5)
        assert all(m.hash_val == result[0].hash_val for m in result)

    def test_minimizer_hash_is_canonical(self):
        """Each minimizer's hash_val should equal canonical_kmer(encoded, k)."""
        import random
        rng = random.Random(0)
        seq = "".join(rng.choice("ACGT") for _ in range(100))
        k, w = 5, 4
        result = extract_minimizers(seq, k=k, w=w)
        from src.encoding import encode_kmer, canonical_kmer
        for m in result:
            raw_kmer = seq[m.position: m.position + k]
            if len(raw_kmer) == k and all(c in "ACGT" for c in raw_kmer):
                expected = canonical_kmer(encode_kmer(raw_kmer), k)
                assert m.hash_val == expected, (
                    f"Minimizer hash mismatch at pos {m.position}: "
                    f"expected {expected}, got {m.hash_val}"
                )

    def test_window_coverage(self):
        """Every window of w k-mers must be represented by at least one minimizer."""
        import random
        rng = random.Random(1)
        k, w = 4, 3
        seq = "".join(rng.choice("ACGT") for _ in range(50))
        result = extract_minimizers(seq, k=k, w=w)
        n_kmers = len(seq) - k + 1
        min_positions = set(m.position for m in result)

        # For each window [i, i+w), at least one position in [i, i+w) must be a minimizer
        for i in range(n_kmers - w + 1):
            window_positions = set(range(i, i + w))
            assert window_positions & min_positions, (
                f"Window starting at k-mer {i} has no minimizer"
            )


class TestCountMinimizerFrequency:
    def test_basic(self):
        result = extract_minimizers("ACGTACGTACGT", k=4, w=3)
        freq = count_minimizer_frequency(result)
        assert isinstance(freq, dict)
        assert all(isinstance(v, int) for v in freq.values())
        assert sum(freq.values()) == len(result)

    def test_all_same(self):
        seq = "A" * 40
        result = extract_minimizers(seq, k=4, w=3)
        freq = count_minimizer_frequency(result)
        assert len(freq) == 1  # only one distinct hash
