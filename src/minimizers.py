"""
src/minimizers.py — Minimizer extraction for both reference and query sequences.

A minimizer is the lexicographically smallest k-mer (by integer encoding)
within a sliding window of w consecutive k-mers.  We use the canonical
(strand-symmetric) form so that forward and reverse-complement hits match.

Reference:
    Roberts et al. (2004) "Reducing storage requirements for biological
    sequence comparison." Bioinformatics 20(18):3363-3369.

    Li, H. (2018) "Minimap2: pairwise alignment for nucleotide sequences."
    Bioinformatics 34(18):3094-3100.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass

from src.encoding import canonical_kmer, rolling_encode


# ---------------------------------------------------------------------------
# Data types
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Minimizer:
    """A single minimizer hit.

    Attributes
    ----------
    hash_val:
        Canonical integer encoding of the minimizer k-mer.
    position:
        0-based start position of the minimizer in the sequence.
    strand:
        0 = forward strand, 1 = reverse-complement strand.
    """

    hash_val: int
    position: int
    strand: int  # 0 or 1


# ---------------------------------------------------------------------------
# Core extraction function
# ---------------------------------------------------------------------------

def extract_minimizers(sequence: str, k: int, w: int) -> list[Minimizer]:
    """Extract all minimizers from *sequence* using parameters k and w.

    Algorithm
    ---------
    We maintain a monotonic deque over a sliding window of w k-mer hashes.
    For each new window position we emit the front of the deque (the minimum).
    Consecutive windows sharing the same minimizer position emit only one
    record (deduplication by position).

    Parameters
    ----------
    sequence:
        DNA string (uppercase A/C/G/T).
    k:
        k-mer length.
    w:
        Window size (number of k-mers per window).

    Returns
    -------
    List of Minimizer objects in order of increasing position.
    """
    if len(sequence) < k + w - 1:
        return []

    # Pre-compute all (position, canonical_hash) pairs
    kmer_hashes: list[tuple[int, int]] = []
    for pos, val in rolling_encode(sequence, k):
        canon = canonical_kmer(val, k)
        kmer_hashes.append((pos, canon))

    if not kmer_hashes:
        return []

    n_kmers = len(kmer_hashes)
    minimizers: list[Minimizer] = []
    last_min_pos: int = -1  # track last emitted minimizer position

    # Monotonic deque: stores indices into kmer_hashes.
    # Front = index of current window minimum (smallest canonical hash).
    # Ties broken by position (leftmost wins for determinism).
    dq: deque[int] = deque()

    # Initialise with first window
    for i in range(min(w, n_kmers)):
        _push_deque(dq, i, kmer_hashes)

    # Emit minimizer for first window
    if dq:
        min_idx = dq[0]
        pos, hval = kmer_hashes[min_idx]
        minimizers.append(Minimizer(hash_val=hval, position=pos, strand=0))
        last_min_pos = pos

    # Slide window
    for i in range(w, n_kmers):
        # Remove indices that have fallen out of the window
        while dq and dq[0] <= i - w:
            dq.popleft()

        _push_deque(dq, i, kmer_hashes)

        min_idx = dq[0]
        pos, hval = kmer_hashes[min_idx]
        if pos != last_min_pos:
            minimizers.append(Minimizer(hash_val=hval, position=pos, strand=0))
            last_min_pos = pos

    return minimizers


def _push_deque(
    dq: deque[int],
    i: int,
    kmer_hashes: list[tuple[int, int]],
) -> None:
    """Push index *i* onto the monotonic deque.

    Maintains invariant: dq contains indices in increasing order, and their
    corresponding hash values are non-decreasing from front to back.
    Ties in hash value: keep the leftmost (smaller index) to ensure
    determinism.
    """
    pos_i, hash_i = kmer_hashes[i]
    while dq:
        j = dq[-1]
        pos_j, hash_j = kmer_hashes[j]
        if hash_j > hash_i or (hash_j == hash_i and pos_j > pos_i):
            dq.pop()
        else:
            break
    dq.append(i)


# ---------------------------------------------------------------------------
# Convenience wrappers
# ---------------------------------------------------------------------------

def extract_minimizers_with_rc(sequence: str, k: int, w: int) -> list[Minimizer]:
    """Extract minimizers from both strands and return merged, sorted list.

    This is the strand-aware version: for the reverse strand we extract
    minimizers from the reverse complement and annotate them with strand=1.
    The position reported for RC minimizers is the position on the *original*
    forward sequence.

    In v1 we use canonical k-mer hashing (min of fwd/rc), so a single forward
    pass already yields strand-symmetric hashes.  This function is provided
    for completeness and future extension.
    """
    # Forward pass with canonical hashing already handles both strands.
    return extract_minimizers(sequence, k, w)


def count_minimizer_frequency(
    minimizers: list[Minimizer],
) -> dict[int, int]:
    """Return a frequency table mapping hash_val -> count."""
    freq: dict[int, int] = {}
    for m in minimizers:
        freq[m.hash_val] = freq.get(m.hash_val, 0) + 1
    return freq
