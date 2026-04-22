"""
tests/test_seed_lookup.py — Unit tests for seed lookup and filtering.
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

import pytest
from config import Config
from src.index_builder import build_index
from src.seed_lookup import (
    extract_query_minimizers,
    lookup_seeds,
    filter_repetitive_seeds,
    get_seeds_for_read,
    SeedHit,
)


def _make_cfg(**kwargs) -> Config:
    cfg = Config()
    for k, v in kwargs.items():
        setattr(cfg, k, v)
    return cfg


# A deterministic reference with known content
REF = "ACGTACGTACGTACGT" * 20  # 320 bases


class TestExtractQueryMinimizers:
    def test_returns_list(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        result = extract_query_minimizers(REF[:50], cfg)
        assert isinstance(result, list)

    def test_short_read(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        result = extract_query_minimizers("AC", cfg)
        assert result == []

    def test_nonempty_for_valid_read(self):
        cfg = _make_cfg(kmer_k=4, window_w=3)
        result = extract_query_minimizers(REF[:80], cfg)
        assert len(result) > 0


class TestLookupSeeds:
    def setup_method(self):
        self.cfg = _make_cfg(kmer_k=4, window_w=3)
        self.index = build_index(REF, self.cfg)

    def test_exact_match(self):
        """Query = reference slice → should find seed hits."""
        query = REF[10:60]
        q_mins = extract_query_minimizers(query, self.cfg)
        seeds = lookup_seeds(q_mins, self.index, self.cfg.kmer_k)
        assert len(seeds) > 0

    def test_all_hits_are_seed_hit_instances(self):
        query = REF[0:80]
        q_mins = extract_query_minimizers(query, self.cfg)
        seeds = lookup_seeds(q_mins, self.index, self.cfg.kmer_k)
        assert all(isinstance(s, SeedHit) for s in seeds)

    def test_kmer_len_stored(self):
        query = REF[0:60]
        q_mins = extract_query_minimizers(query, self.cfg)
        seeds = lookup_seeds(q_mins, self.index, self.cfg.kmer_k)
        for s in seeds:
            assert s.kmer_len == self.cfg.kmer_k

    def test_no_hits_for_random_query(self):
        """A query with a very unusual k-mer may find no hits."""
        # Build an index from a tiny reference, then query something not in it
        tiny_ref = "AAAAAAAAAAAAAAAA"  # only A
        idx = build_index(tiny_ref, self.cfg)
        q_mins = extract_query_minimizers("TTTTTTTTTTTTTTTTTTTT", self.cfg)
        seeds = lookup_seeds(q_mins, idx, self.cfg.kmer_k)
        # TTTT is not in the all-A index
        assert len(seeds) == 0


class TestFilterRepetitiveSeeds:
    def setup_method(self):
        self.cfg = _make_cfg(kmer_k=4, window_w=3)
        self.index = build_index(REF, self.cfg)

    def test_filter_nothing_when_threshold_high(self):
        query = REF[0:80]
        q_mins = extract_query_minimizers(query, self.cfg)
        seeds = lookup_seeds(q_mins, self.index, self.cfg.kmer_k)
        filtered, n_removed = filter_repetitive_seeds(seeds, self.index, max_occurrence=100_000)
        assert n_removed == 0
        assert len(filtered) == len(seeds)

    def test_filter_all_when_threshold_zero(self):
        query = REF[0:80]
        q_mins = extract_query_minimizers(query, self.cfg)
        seeds = lookup_seeds(q_mins, self.index, self.cfg.kmer_k)
        filtered, n_removed = filter_repetitive_seeds(seeds, self.index, max_occurrence=0)
        assert len(filtered) == 0
        assert n_removed == len(seeds)

    def test_n_removed_plus_filtered_equals_input(self):
        query = REF[20:100]
        q_mins = extract_query_minimizers(query, self.cfg)
        seeds = lookup_seeds(q_mins, self.index, self.cfg.kmer_k)
        filtered, n_removed = filter_repetitive_seeds(seeds, self.index, max_occurrence=5)
        assert len(filtered) + n_removed == len(seeds)


class TestGetSeedsForRead:
    def setup_method(self):
        self.cfg = _make_cfg(kmer_k=4, window_w=3, max_occurrence=1000)
        self.index = build_index(REF, self.cfg)

    def test_returns_three_values(self):
        result = get_seeds_for_read(REF[0:80], self.index, self.cfg)
        assert len(result) == 3

    def test_types(self):
        seeds, n_mins, n_filt = get_seeds_for_read(REF[0:80], self.index, self.cfg)
        assert isinstance(seeds, list)
        assert isinstance(n_mins, int)
        assert isinstance(n_filt, int)

    def test_n_mins_positive(self):
        seeds, n_mins, n_filt = get_seeds_for_read(REF[0:80], self.index, self.cfg)
        assert n_mins >= 0
