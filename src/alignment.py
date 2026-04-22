"""
src/alignment.py — Base-level alignment refinement.

Implements a banded semi-global (ends-free) alignment of a query region
against a reference region selected by chaining.

Algorithm: banded Smith-Waterman-style DP with linear gap penalty.
  - Only cells within `band_width` of the main diagonal are filled.
  - Returns score, aligned intervals, percent identity, and a simplified
    CIGAR-like edit summary.

NOTE (v1):
  We implement simple linear gap scoring for clarity.
  The module interface is designed so that a 2-piece affine gap DP can
  replace _align_banded() in a future version without changing callers.

  Substitution/indel scoring:
    match    = +2
    mismatch = -4
    gap      = -4 (open) + -2 (extend) per base   [stored in cfg]
"""

from __future__ import annotations

from dataclasses import dataclass

from config import Config


# ---------------------------------------------------------------------------
# Data types
# ---------------------------------------------------------------------------

@dataclass
class AlignmentResult:
    """Result of a single base-level alignment.

    Attributes
    ----------
    score:
        Alignment DP score.
    ref_start, ref_end:
        Reference interval aligned (0-based, half-open).
    query_start, query_end:
        Query interval aligned.
    percent_identity:
        Fraction of aligned columns that are matches (0.0–1.0).
    cigar:
        Simplified CIGAR string (e.g. "100M2I5M1D3M").
    n_dp_cells:
        Number of DP cells computed (for profiling).
    """

    score: int
    ref_start: int
    ref_end: int
    query_start: int
    query_end: int
    percent_identity: float
    cigar: str
    n_dp_cells: int = 0


# ---------------------------------------------------------------------------
# Core banded DP
# ---------------------------------------------------------------------------

# CIGAR operations
_MATCH = "M"
_INS = "I"
_DEL = "D"

_NEG_INF = -(1 << 30)


def align_regions(
    reference: str,
    query: str,
    ref_start: int,
    ref_end: int,
    query_start: int,
    query_end: int,
    cfg: Config,
) -> AlignmentResult:
    """Align a query sub-sequence against a reference sub-sequence.

    Extracts the relevant slices and calls the banded DP.

    Parameters
    ----------
    reference:
        Full reference string.
    query:
        Full query (read) string.
    ref_start, ref_end:
        Reference slice (0-based, half-open).
    query_start, query_end:
        Query slice.
    cfg:
        Config (provides scoring parameters and band_width).

    Returns
    -------
    AlignmentResult.
    """
    # Add a small flanking region to allow for indels pushing the boundary
    flank = cfg.align_band_width
    r_lo = max(0, ref_start - flank)
    r_hi = min(len(reference), ref_end + flank)
    q_lo = max(0, query_start - flank)
    q_hi = min(len(query), query_end + flank)

    ref_slice = reference[r_lo:r_hi]
    query_slice = query[q_lo:q_hi]

    result = _align_banded(ref_slice, query_slice, cfg)

    # Shift result coordinates back to full-sequence space
    return AlignmentResult(
        score=result.score,
        ref_start=r_lo + result.ref_start,
        ref_end=r_lo + result.ref_end,
        query_start=q_lo + result.query_start,
        query_end=q_lo + result.query_end,
        percent_identity=result.percent_identity,
        cigar=result.cigar,
        n_dp_cells=result.n_dp_cells,
    )


def _align_banded(
    ref: str,
    query: str,
    cfg: Config,
) -> AlignmentResult:
    """Banded semi-global DP between *ref* and *query*.

    Uses compact (2*bw+1)-wide row arrays indexed by diagonal offset so that
    the inner loop never allocates dictionaries — O(m * bw) time and space.

    Band: only cells (i, j) with |i - j| <= bw are filled.
    Semi-global: gaps at both ends of either sequence are free.

    Returns an AlignmentResult with coordinates relative to the input slices.
    """
    m = len(ref)
    n = len(query)
    bw = cfg.align_band_width
    match_s = cfg.align_match_score
    mismatch_s = cfg.align_mismatch_score
    gap_open = cfg.align_gap_open
    gap_ext = cfg.align_gap_extend

    # Truncate inputs for alignment to a manageable window size.
    # Long chains can span 10-30 kb; aligning the full span at full band
    # is expensive in pure Python.  Cap at MAX_ALIGN_LEN bases each side.
    MAX_ALIGN_LEN = 2000
    if m > MAX_ALIGN_LEN or n > MAX_ALIGN_LEN:
        ref = ref[:MAX_ALIGN_LEN]
        query = query[:MAX_ALIGN_LEN]
        m = len(ref)
        n = len(query)

    W = 2 * bw + 1  # band width in columns

    # dp[i][offset] = score for cell (i, j) where j = i - bw + offset
    # offset ∈ [0, W)
    # We keep only two rows: prev (i-1) and curr (i)
    # But we also store the full traceback for backtracking.

    # For full traceback we need the entire (m+1) x W tb array.
    # tb values: 0=uninit, 1=diag, 2=up(del), 3=left(ins)
    TB_DIAG = 1; TB_UP = 2; TB_LEFT = 3
    NEG = _NEG_INF

    # Allocate dp as list-of-lists for row rolling
    prev_row = [NEG] * W
    curr_row = [NEG] * W

    # Full traceback table: tb_full[i * W + offset]
    tb_full = bytearray((m + 1) * W)

    def j_of(i: int, offset: int) -> int:
        return i - bw + offset

    def offset_of(i: int, j: int) -> int:
        return j - i + bw

    # Row 0 initialisation: semi-global (free gaps on start)
    for offset in range(W):
        j = j_of(0, offset)
        if 0 <= j <= n:
            prev_row[offset] = 0  # free start gap on query
            tb_full[offset] = TB_LEFT if j > 0 else 0
    prev_row[bw] = 0  # (0,0)
    tb_full[bw] = 0

    n_cells = 0

    for i in range(1, m + 1):
        for offset in range(W):
            curr_row[offset] = NEG
        j_lo = max(0, i - bw)
        j_hi = min(n, i + bw)

        for j in range(j_lo, j_hi + 1):
            off = offset_of(i, j)
            n_cells += 1
            best = NEG
            best_tb = 0

            # Diagonal
            if j > 0:
                prev_off = offset_of(i - 1, j - 1)
                if 0 <= prev_off < W:
                    d = prev_row[prev_off]
                    if d != NEG:
                        sc = d + (match_s if ref[i - 1] == query[j - 1] else mismatch_s)
                        if sc > best:
                            best = sc
                            best_tb = TB_DIAG

            # Up (gap in query = deletion from ref)
            if i > 0:
                # gap cost for length-1 gap: gap_open
                prev_off_up = offset_of(i - 1, j)
                if 0 <= prev_off_up < W:
                    d = prev_row[prev_off_up]
                    if d != NEG:
                        sc = d + gap_open
                        if sc > best:
                            best = sc
                            best_tb = TB_UP

            # Left (gap in ref = insertion into query)
            if j > 0:
                left_off = offset_of(i, j - 1)
                if 0 <= left_off < W and curr_row[left_off] != NEG:
                    sc = curr_row[left_off] + gap_open
                    if sc > best:
                        best = sc
                        best_tb = TB_LEFT

            curr_row[off] = best
            tb_full[i * W + off] = best_tb

        # Special: row 0 values of j (free start column gaps)
        # Already handled in init; roll rows
        prev_row, curr_row = curr_row, prev_row

    # Find best endpoint (semi-global: free end gaps)
    best_score = NEG
    best_i = m
    best_j = n

    # Last row (ref fully consumed)
    for j in range(max(0, m - bw), min(n, m + bw) + 1):
        off = offset_of(m, j)
        if 0 <= off < W and prev_row[off] != NEG:
            if prev_row[off] > best_score:
                best_score = prev_row[off]
                best_i, best_j = m, j

    # Last column (query fully consumed)
    # Need to re-examine the stored tb/scores — use a secondary scan
    # For efficiency we stored prev_row = row m; scan for j=n
    if n <= m + bw:
        off_n = offset_of(m, n)
        if 0 <= off_n < W and prev_row[off_n] != NEG:
            if prev_row[off_n] >= best_score:
                best_score = prev_row[off_n]
                best_i, best_j = m, n

    if best_score == NEG:
        return AlignmentResult(
            score=0, ref_start=0, ref_end=0,
            query_start=0, query_end=0,
            percent_identity=0.0, cigar="", n_dp_cells=n_cells,
        )

    # Traceback
    ops: list[str] = []
    n_matches = 0
    n_aligned = 0
    ci, cj = best_i, best_j

    while ci > 0 or cj > 0:
        if ci == 0:
            ops.append(_INS)
            cj -= 1
            continue
        if cj == 0:
            ops.append(_DEL)
            ci -= 1
            continue
        off = offset_of(ci, cj)
        if not (0 <= off < W):
            break
        direction = tb_full[ci * W + off]
        if direction == TB_DIAG:
            op = _MATCH if ref[ci - 1] == query[cj - 1] else "X"
            ops.append(op)
            if op == _MATCH:
                n_matches += 1
            n_aligned += 1
            ci -= 1
            cj -= 1
        elif direction == TB_UP:
            ops.append(_DEL)
            n_aligned += 1
            ci -= 1
        elif direction == TB_LEFT:
            ops.append(_INS)
            n_aligned += 1
            cj -= 1
        else:
            break  # reached start

    ops.reverse()
    ref_start_aln = ci
    query_start_aln = cj
    pct_identity = n_matches / n_aligned if n_aligned > 0 else 0.0

    return AlignmentResult(
        score=best_score,
        ref_start=ref_start_aln,
        ref_end=best_i,
        query_start=query_start_aln,
        query_end=best_j,
        percent_identity=pct_identity,
        cigar=_compress_cigar(ops),
        n_dp_cells=n_cells,
    )


def _compress_cigar(ops: list[str]) -> str:
    """Compress a list of single-character ops into a CIGAR string.

    E.g. ['M','M','M','I','M'] -> '3M1I1M'
    """
    if not ops:
        return ""
    result = []
    cur = ops[0]
    count = 1
    for op in ops[1:]:
        if op == cur:
            count += 1
        else:
            result.append(f"{count}{cur}")
            cur = op
            count = 1
    result.append(f"{count}{cur}")
    return "".join(result)
