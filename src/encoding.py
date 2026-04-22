"""
src/encoding.py — 2-bit DNA encoding utilities.

Encodes DNA bases as 2-bit integers:
    A = 0b00 = 0
    C = 0b01 = 1
    G = 0b10 = 2
    T = 0b11 = 3

k-mers are packed into a single integer (big-endian, most-significant = leftmost base).
"""

from __future__ import annotations

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

BASE_TO_BITS: dict[str, int] = {"A": 0, "C": 1, "G": 2, "T": 3}
BITS_TO_BASE: dict[int, str] = {0: "A", 1: "C", 2: "G", 3: "T"}

COMPLEMENT_BITS: dict[int, int] = {0: 3, 1: 2, 2: 1, 3: 0}  # A<->T, C<->G


def encode_base(base: str) -> int:
    """Encode a single DNA base character to 2-bit integer.

    Parameters
    ----------
    base:
        One of 'A', 'C', 'G', 'T' (uppercase).

    Returns
    -------
    int in [0, 3].

    Raises
    ------
    ValueError if base is not in the DNA alphabet.
    """
    try:
        return BASE_TO_BITS[base]
    except KeyError:
        raise ValueError(f"Invalid DNA base: {base!r}. Must be one of A, C, G, T.")


def decode_base(bits: int) -> str:
    """Decode a 2-bit integer to a DNA base character."""
    try:
        return BITS_TO_BASE[bits]
    except KeyError:
        raise ValueError(f"Invalid 2-bit base code: {bits}. Must be in [0, 3].")


def encode_kmer(kmer: str) -> int:
    """Pack a k-mer string into a single integer.

    The leftmost base occupies the most-significant bits.

    Parameters
    ----------
    kmer:
        DNA string of length k. All characters must be in {A, C, G, T}.

    Returns
    -------
    Integer encoding of the k-mer.
    """
    val = 0
    for base in kmer:
        val = (val << 2) | encode_base(base)
    return val


def decode_kmer(val: int, k: int) -> str:
    """Decode an integer-encoded k-mer back to a DNA string.

    Parameters
    ----------
    val:
        Integer encoding.
    k:
        Length of the k-mer (needed to determine number of bits).
    """
    bases: list[str] = []
    for _ in range(k):
        bases.append(decode_base(val & 3))
        val >>= 2
    return "".join(reversed(bases))


def reverse_complement_encoded(val: int, k: int) -> int:
    """Compute the reverse complement of an integer-encoded k-mer.

    Parameters
    ----------
    val:
        Integer encoding of a k-mer of length k.
    k:
        k-mer length.

    Returns
    -------
    Integer encoding of the reverse complement.
    """
    rc = 0
    for _ in range(k):
        rc = (rc << 2) | COMPLEMENT_BITS[val & 3]
        val >>= 2
    return rc


def canonical_kmer(val: int, k: int) -> int:
    """Return the lexicographically smaller of a k-mer and its reverse complement.

    Using the canonical form ensures strand-independent indexing.
    """
    rc = reverse_complement_encoded(val, k)
    return min(val, rc)


def rolling_encode(sequence: str, k: int):
    """Yield (position, kmer_int) pairs for all k-mers in *sequence*.

    Uses a rolling (sliding-window) encoding: each step drops the leftmost
    base and appends the new rightmost base in O(1) arithmetic.

    Parameters
    ----------
    sequence:
        DNA string.
    k:
        k-mer length.

    Yields
    ------
    (int, int) — (start_position, integer_encoded_kmer)
    """
    if len(sequence) < k:
        return

    mask = (1 << (2 * k)) - 1  # bitmask for k bases

    # Seed the first k-mer
    val = 0
    for i in range(k):
        b = BASE_TO_BITS.get(sequence[i], -1)
        if b == -1:
            # Non-ACGT base — restart
            val = 0
            # We'll handle this by re-seeding after the invalid window
            # For simplicity in v1, skip windows with non-ACGT bases
            # by yielding nothing from a fresh seed below.
            # Re-implement with a streak counter if needed.
            break
        val = (val << 2) | b
    else:
        yield 0, val

    # Slide the window
    for i in range(k, len(sequence)):
        b = BASE_TO_BITS.get(sequence[i], -1)
        if b == -1:
            # Invalid base encountered; skip ahead k positions
            # (re-seed on next valid window)
            val = 0
            skip_end = i + k
            j = i + 1
            while j < skip_end and j < len(sequence):
                nb = BASE_TO_BITS.get(sequence[j], -1)
                if nb == -1:
                    val = 0
                    skip_end = j + k
                else:
                    val = (val << 2) | nb
                j += 1
            if j - i == k:
                yield i - k + 1, val & mask
            continue
        val = ((val << 2) | b) & mask
        yield i - k + 1, val
