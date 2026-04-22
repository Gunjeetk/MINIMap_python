"""
src/seed_lookup.py — Query minimizer extraction and seed lookup in the reference index.

This module handles stages 6–8 of the pipeline:
  6. Query minimizer extraction
  7. Seed lookup
  8. Repetitive minimizer filtering
"""

from __future__ import annotations

from dataclasses import dataclass

from config import Config
from src.index_builder import ReferenceIndex
from src.minimizers import Minimizer, extract_minimizers


# ---------------------------------------------------------------------------
# Data types
# ---------------------------------------------------------------------------

@dataclass
class SeedHit:
    """A single seed hit pairing a query minimizer to a reference position.

    Attributes
    ----------
    query_pos:
        0-based start position of the minimizer k-mer in the query read.
    ref_pos:
        0-based start position of the matching minimizer in the reference.
    hash_val:
        Shared minimizer hash value.
    kmer_len:
        k-mer length (= seed span).
    strand:
        0 = forward, 1 = reverse complement.
    """

    query_pos: int
    ref_pos: int
    hash_val: int
    kmer_len: int
    strand: int = 0


# ---------------------------------------------------------------------------
# Stage 6: Query minimizer extraction
# ---------------------------------------------------------------------------

def extract_query_minimizers(read: str, cfg: Config) -> list[Minimizer]:
    """Extract minimizers from a query read.

    Uses the same k and w as the reference index.

    Parameters
    ----------
    read:
        Query DNA sequence.
    cfg:
        Config object.

    Returns
    -------
    List of Minimizer objects for the query.
    """
    return extract_minimizers(read, cfg.kmer_k, cfg.window_w)


# ---------------------------------------------------------------------------
# Stage 7: Seed lookup
# ---------------------------------------------------------------------------

def lookup_seeds(
    query_minimizers: list[Minimizer],
    index: ReferenceIndex,
    k: int,
    max_occurrence: int,
) -> list[SeedHit]:
    """Look up each query minimizer in the reference index, filtering repetitive ones.

    Parameters
    ----------
    query_minimizers:
        Minimizers extracted from the query read.
    index:
        Pre-built reference index.
    k:
        k-mer length.
    max_occurrence:
        Maximum allowed occurrences for a minimizer.

    Returns
    -------
    List of SeedHit objects (unsorted, may contain many hits per minimizer).
    """
    hits: list[SeedHit] = []
    for m in query_minimizers:
        if index.frequency(m.hash_val) <= max_occurrence:
            ref_positions = index.lookup(m.hash_val)
            for rp in ref_positions:
                hits.append(
                    SeedHit(
                        query_pos=m.position,
                        ref_pos=rp,
                        hash_val=m.hash_val,
                        kmer_len=k,
                        strand=m.strand,
                    )
                )
    return hits


# ---------------------------------------------------------------------------
# Stage 8: Repetitive minimizer filtering
# ---------------------------------------------------------------------------

def filter_repetitive_seeds(
    seeds: list[SeedHit],
    index: ReferenceIndex,
    max_occurrence: int,
) -> tuple[list[SeedHit], int]:
    """Remove seeds from highly repetitive minimizers.

    A minimizer is considered repetitive if it appears more than
    *max_occurrence* times in the reference index.

    Parameters
    ----------
    seeds:
        Raw seed hits.
    index:
        Reference index (provides frequency information).
    max_occurrence:
        Frequency threshold; minimizers above this count are discarded.

    Returns
    -------
    (filtered_seeds, n_filtered)
        filtered_seeds: seeds that pass the frequency filter.
        n_filtered: number of seeds removed.
    """
    filtered: list[SeedHit] = []
    n_filtered = 0
    for s in seeds:
        if index.frequency(s.hash_val) <= max_occurrence:
            filtered.append(s)
        else:
            n_filtered += 1
    return filtered, n_filtered


# ---------------------------------------------------------------------------
# Combined convenience function
# ---------------------------------------------------------------------------

def get_seeds_for_read(
    read: str,
    index: ReferenceIndex,
    cfg: Config,
) -> tuple[list[SeedHit], int, int]:
    """Run stages 6–8 for a single read.

    Returns
    -------
    (filtered_seeds, n_query_minimizers, n_filtered)
    """
    query_mins = extract_query_minimizers(read, cfg)
    raw_seeds = lookup_seeds(query_mins, index, cfg.kmer_k, cfg.max_occurrence)
    filtered_seeds, n_filtered = filter_repetitive_seeds(
        raw_seeds, index, cfg.max_occurrence
    )
    return filtered_seeds, len(query_mins), n_filtered
