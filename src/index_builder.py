"""
src/index_builder.py — Build a hash-table index from reference minimizers.

Index structure:
    hash_val (int) -> sorted list of reference positions (list[int])

This is the offline step: run once on the reference, persist to disk.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from config import Config
from src.minimizers import Minimizer, extract_minimizers


# ---------------------------------------------------------------------------
# Index data structure
# ---------------------------------------------------------------------------

@dataclass
class ReferenceIndex:
    """Hash-table index mapping minimizer hashes to reference positions.

    Attributes
    ----------
    table:
        Dict mapping minimizer hash_val to sorted list of 0-based reference
        positions where that minimizer occurs.
    k:
        k-mer length used to build the index.
    w:
        Window size used to build the index.
    ref_length:
        Length of the indexed reference.
    total_minimizers:
        Total number of minimizer records inserted (with duplicates).
    distinct_minimizers:
        Number of distinct hash values.
    freq_table:
        Frequency table: hash_val -> occurrence count.
    """

    table: dict[int, list[int]] = field(default_factory=dict)
    k: int = 15
    w: int = 10
    ref_length: int = 0
    total_minimizers: int = 0
    distinct_minimizers: int = 0
    freq_table: dict[int, int] = field(default_factory=dict)

    # ---------- query API ----------

    def lookup(self, hash_val: int) -> list[int]:
        """Return sorted list of reference positions for a minimizer hash.

        Returns an empty list if the hash is not in the index.
        """
        return self.table.get(hash_val, [])

    def frequency(self, hash_val: int) -> int:
        """Return occurrence count for a minimizer hash."""
        return self.freq_table.get(hash_val, 0)

    # ---------- statistics ----------

    def bucket_sizes(self) -> list[int]:
        """Return a list of all bucket sizes (number of positions per hash)."""
        return [len(v) for v in self.table.values()]

    def average_bucket_size(self) -> float:
        sizes = self.bucket_sizes()
        return sum(sizes) / len(sizes) if sizes else 0.0

    def max_bucket_size(self) -> int:
        sizes = self.bucket_sizes()
        return max(sizes) if sizes else 0

    def memory_estimate_bytes(self) -> int:
        """Rough memory footprint estimate for the index table (positions only)."""
        # Each position is a Python int (~28 bytes); list overhead ~56 bytes per bucket
        n_positions = self.total_minimizers
        n_buckets = self.distinct_minimizers
        return n_positions * 28 + n_buckets * 56


# ---------------------------------------------------------------------------
# Builder function
# ---------------------------------------------------------------------------

def build_index(reference: str, cfg: Config) -> ReferenceIndex:
    """Extract minimizers from *reference* and build a hash-table index.

    Parameters
    ----------
    reference:
        Full reference DNA string.
    cfg:
        Config (provides k, w).

    Returns
    -------
    Populated ReferenceIndex.
    """
    k = cfg.kmer_k
    w = cfg.window_w

    minimizers: list[Minimizer] = extract_minimizers(reference, k, w)

    table: dict[int, list[int]] = {}
    for m in minimizers:
        if m.hash_val not in table:
            table[m.hash_val] = []
        table[m.hash_val].append(m.position)

    # Sort each bucket by position (should already be roughly sorted,
    # but guarantee it for binary-search-based lookups later)
    for bucket in table.values():
        bucket.sort()

    # Build frequency table
    freq_table: dict[int, int] = {hv: len(positions) for hv, positions in table.items()}

    index = ReferenceIndex(
        table=table,
        k=k,
        w=w,
        ref_length=len(reference),
        total_minimizers=len(minimizers),
        distinct_minimizers=len(table),
        freq_table=freq_table,
    )

    return index
