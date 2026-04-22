"""
tests/test_encoding.py — Unit tests for src/encoding.py
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

import pytest
from src.encoding import (
    encode_base,
    decode_base,
    encode_kmer,
    decode_kmer,
    reverse_complement_encoded,
    canonical_kmer,
    rolling_encode,
)


class TestEncodeBase:
    def test_all_bases(self):
        assert encode_base("A") == 0
        assert encode_base("C") == 1
        assert encode_base("G") == 2
        assert encode_base("T") == 3

    def test_invalid_base(self):
        with pytest.raises(ValueError):
            encode_base("N")

    def test_roundtrip(self):
        for base in "ACGT":
            assert decode_base(encode_base(base)) == base


class TestEncodeKmer:
    def test_simple(self):
        # "ACG" → 0b000110 = 6
        assert encode_kmer("ACG") == 0b000110

    def test_single_base(self):
        assert encode_kmer("A") == 0
        assert encode_kmer("T") == 3

    def test_roundtrip(self):
        for kmer in ["ACGT", "AAAA", "TTTT", "GCGC", "AACCGGTT"]:
            val = encode_kmer(kmer)
            assert decode_kmer(val, len(kmer)) == kmer

    def test_kmer_ordering(self):
        # Lexicographically, AAAA < AAAC < AAAG < AAAT
        assert encode_kmer("AAAA") < encode_kmer("AAAC")
        assert encode_kmer("AAAC") < encode_kmer("AAAG")
        assert encode_kmer("AAAG") < encode_kmer("AAAT")


class TestReverseComplement:
    def test_simple(self):
        # RC("ACGT") = "ACGT" (palindrome)
        val = encode_kmer("ACGT")
        rc = reverse_complement_encoded(val, 4)
        assert decode_kmer(rc, 4) == "ACGT"

    def test_known(self):
        # RC("AAAA") = "TTTT"
        val = encode_kmer("AAAA")
        rc = reverse_complement_encoded(val, 4)
        assert decode_kmer(rc, 4) == "TTTT"

    def test_known_2(self):
        # RC("ACGT") = "ACGT"
        # RC("AACG") = "CGTT"
        val = encode_kmer("AACG")
        rc = reverse_complement_encoded(val, 4)
        assert decode_kmer(rc, 4) == "CGTT"


class TestCanonicalKmer:
    def test_canonical_is_min(self):
        kmer = "AACG"
        val = encode_kmer(kmer)
        canon = canonical_kmer(val, 4)
        rc_val = reverse_complement_encoded(val, 4)
        assert canon == min(val, rc_val)

    def test_palindrome(self):
        # "ACGT" is a palindrome — canonical should equal itself
        val = encode_kmer("ACGT")
        assert canonical_kmer(val, 4) == val


class TestRollingEncode:
    def test_basic(self):
        seq = "ACGTA"
        k = 3
        result = list(rolling_encode(seq, k))
        kmers_expected = ["ACG", "CGT", "GTA"]
        assert len(result) == len(kmers_expected)
        for (pos, val), expected in zip(result, kmers_expected):
            assert decode_kmer(val, k) == expected

    def test_exact_positions(self):
        seq = "AAACCC"
        k = 2
        result = list(rolling_encode(seq, k))
        positions = [p for p, _ in result]
        assert positions == list(range(len(seq) - k + 1))

    def test_short_sequence(self):
        # Sequence shorter than k should yield nothing
        result = list(rolling_encode("AC", 5))
        assert result == []
