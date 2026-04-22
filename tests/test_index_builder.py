"""
tests/test_index_builder.py — Unit tests for src/index_builder.py
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

import pytest
from config import Config
from src.index_builder import build_index, ReferenceIndex


def _make_cfg(**kwargs) -> Config:
    cfg = Config()
    for k, v in kwargs.items():
        setattr(cfg, k, v)
    return cfg


class TestBuildIndex:
    def test_returns_reference_index(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        ref = "ACGTACGTACGTACGT"
        idx = build_index(ref, cfg)
        assert isinstance(idx, ReferenceIndex)

    def test_ref_length_stored(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        ref = "ACGTACGTACGT"
        idx = build_index(ref, cfg)
        assert idx.ref_length == len(ref)

    def test_k_w_stored(self):
        cfg = _make_cfg(kmer_k=5, window_w=4)
        ref = "ACGTACGTACGTACGT"
        idx = build_index(ref, cfg)
        assert idx.k == 5
        assert idx.w == 4

    def test_lookup_returns_list(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        ref = "ACGTACGTACGT"
        idx = build_index(ref, cfg)
        for hv in list(idx.table.keys())[:3]:
            result = idx.lookup(hv)
            assert isinstance(result, list)
            assert len(result) >= 1

    def test_lookup_missing_returns_empty(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        ref = "ACGTACGT"
        idx = build_index(ref, cfg)
        assert idx.lookup(999_999_999) == []

    def test_bucket_positions_sorted(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        ref = "ACGTACGTACGTACGT" * 4
        idx = build_index(ref, cfg)
        for positions in idx.table.values():
            assert positions == sorted(positions)

    def test_frequency_table_consistent(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        ref = "ACGTACGTACGTACGT" * 2
        idx = build_index(ref, cfg)
        for hv, cnt in idx.freq_table.items():
            assert cnt == len(idx.table[hv])

    def test_distinct_minimizers_count(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        ref = "ACGTACGTACGTACGT"
        idx = build_index(ref, cfg)
        assert idx.distinct_minimizers == len(idx.table)

    def test_total_minimizers_count(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        ref = "ACGTACGTACGTACGT"
        idx = build_index(ref, cfg)
        total = sum(len(v) for v in idx.table.values())
        assert idx.total_minimizers == total

    def test_repetitive_sequence_has_high_bucket(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        ref = "ACGT" * 50  # heavily repetitive
        idx = build_index(ref, cfg)
        assert idx.max_bucket_size() > 1

    def test_memory_estimate_positive(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        ref = "ACGTACGTACGT" * 5
        idx = build_index(ref, cfg)
        assert idx.memory_estimate_bytes() > 0

    def test_average_bucket_size(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        ref = "ACGTACGTACGT" * 5
        idx = build_index(ref, cfg)
        avg = idx.average_bucket_size()
        assert avg > 0
        # Average must be between 1 and max
        assert avg <= idx.max_bucket_size()
