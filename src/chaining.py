"""
src/chaining.py — Dynamic programming chain scoring over sorted anchors.

Implements the Minimap2-style chaining recurrence:

    f(i) = max(
        w_i,
        max over j < i: f(j) + a(j,i) - b(j,i)
    )

Where:
    w_i      = anchor span (seed weight)
    a(j,i)   = min(min(x_i-x_j, y_i-y_j), w_i)  — match contribution
    b(j,i)   = gap penalty (linear in gap size)

Collinearity constraints:
    - x_i > x_j  (reference order)
    - y_i > y_j  (query order)
    - x_i - x_j <= max_ref_gap
    - y_i - y_j <= max_query_gap
    - diagonal consistency: |dref - dquery| <= some tolerance

Reference:
    Li, H. (2018) Minimap2 supplementary methods.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from config import Config
from src.anchors import Anchor


# ---------------------------------------------------------------------------
# Data types
# ---------------------------------------------------------------------------

@dataclass
class Chain:
    """A single chained alignment region.

    Attributes
    ----------
    anchors:
        Ordered list of Anchor objects that form the chain (by ref_pos).
    score:
        DP score of the chain.
    ref_start, ref_end:
        Reference interval [ref_start, ref_end).
    query_start, query_end:
        Query interval [query_start, query_end).
    n_anchors:
        Number of anchors in the chain.
    is_primary:
        True if this is a primary chain; False if secondary.
    mapq:
        Mapping quality (filled in by mapq module).
    """

    anchors: list[Anchor] = field(default_factory=list)
    score: float = 0.0
    ref_start: int = 0
    ref_end: int = 0
    query_start: int = 0
    query_end: int = 0
    n_anchors: int = 0
    is_primary: bool = True
    mapq: int = 0

    def span_ref(self) -> int:
        return self.ref_end - self.ref_start

    def span_query(self) -> int:
        return self.query_end - self.query_start


# ---------------------------------------------------------------------------
# Gap penalty helpers
# ---------------------------------------------------------------------------

def _gap_penalty(dref: int, dquery: int) -> float:
    """Compute chaining gap penalty between two anchors.

    Approximates the Minimap2 gap penalty:
        b(j,i) = 0.01 * w * |dref - dquery| + 0.5 * log2(|dref - dquery| + 1)

    For v1 we use a simplified linear penalty that is easy to reason about.
    Document the approximation so a future version can replace it precisely.

    NOTE (v1 approximation): We use a simpler formulation than Minimap2's
    exact 2-piece affine gap penalty.  The qualitative behaviour is the same.
    """
    gap = abs(dref - dquery)
    if gap == 0:
        return 0.0
    # Linear term + log term (avoids over-penalising large but consistent gaps)
    return 0.01 * gap + 0.5 * math.log2(gap + 1)


# ---------------------------------------------------------------------------
# Core chaining DP
# ---------------------------------------------------------------------------

def chain_anchors(
    anchors: list[Anchor],
    cfg: Config,
) -> tuple[list[Chain], int]:
    """Run the chaining DP over a sorted anchor list.

    Parameters
    ----------
    anchors:
        Anchor list sorted by (ref_pos, query_pos).
    cfg:
        Config (max_ref_gap, max_query_gap, chain_max_predecessors, etc.)

    Returns
    -------
    (chains, total_predecessor_checks)
        chains: list of Chain objects reconstructed by traceback.
        total_predecessor_checks: total number of predecessor evaluations
            (useful for profiling).
    """
    n = len(anchors)
    if n == 0:
        return [], 0

    # DP score array
    f: list[float] = [float(a.span) for a in anchors]
    # Predecessor pointer (-1 = no predecessor)
    pred: list[int] = [-1] * n

    total_checks = 0

    for i in range(1, n):
        ai = anchors[i]

        # Bounded predecessor window: only look back up to h predecessors
        lo = max(0, i - cfg.chain_max_predecessors)

        for j in range(i - 1, lo - 1, -1):
            total_checks += 1
            aj = anchors[j]

            dref = ai.ref_pos - aj.ref_pos
            dquery = ai.query_pos - aj.query_pos

            # Collinearity constraints
            if dref <= 0:
                continue
            if dquery <= 0:
                continue
            if dref > cfg.chain_max_ref_gap:
                # Anchors are sorted by ref_pos; once we exceed the gap
                # all further predecessors (smaller j) will also exceed it.
                break
            if dquery > cfg.chain_max_query_gap:
                continue

            # Diagonal consistency: dref and dquery should be close
            # (allow some deviation for indels, but not too large)
            diag_diff = abs(dref - dquery)
            max_allowed_diag = min(dref, dquery) // 2 + ai.span * 4
            if diag_diff > max_allowed_diag:
                continue

            # Match contribution a(j,i)
            a_ji = ai.span

            # Gap penalty b(j,i)
            b_ji = _gap_penalty(dref, dquery)

            candidate = f[j] + a_ji - b_ji
            if candidate > f[i]:
                f[i] = candidate
                pred[i] = j

    # ---------- Traceback ----------
    chains = _traceback(anchors, f, pred, cfg)
    return chains, total_checks


def _traceback(
    anchors: list[Anchor],
    f: list[float],
    pred: list[int],
    cfg: Config,
) -> list[Chain]:
    """Reconstruct chains by following predecessor pointers.

    We find local score maxima (no anchor in a better chain claims this
    anchor as the best chain endpoint), then trace back to build each chain.
    """
    n = len(anchors)
    used = [False] * n

    # Sort anchor indices by descending DP score to greedily assign chains
    order = sorted(range(n), key=lambda i: -f[i])

    chains: list[Chain] = []

    for start in order:
        if used[start]:
            continue
        if f[start] < cfg.chain_min_score:
            continue

        # Trace back
        chain_indices: list[int] = []
        cur = start
        while cur != -1:
            if used[cur]:
                break
            chain_indices.append(cur)
            used[cur] = True
            cur = pred[cur]

        chain_indices.reverse()  # now in order of increasing ref_pos

        if len(chain_indices) < cfg.chain_min_anchors:
            continue

        chain_anchors_list = [anchors[i] for i in chain_indices]
        first = chain_anchors_list[0]
        last = chain_anchors_list[-1]

        chain = Chain(
            anchors=chain_anchors_list,
            score=f[start],
            ref_start=first.ref_pos,
            ref_end=last.ref_pos + last.span,
            query_start=first.query_pos,
            query_end=last.query_pos + last.span,
            n_anchors=len(chain_anchors_list),
        )
        chains.append(chain)

    # Sort chains by descending score
    chains.sort(key=lambda c: -c.score)
    return chains
