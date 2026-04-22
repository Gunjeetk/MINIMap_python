"""
src/io_utils.py — Utility functions for reading and writing pipeline outputs.

Supports:
    - JSONL (JSON Lines) for anchors, chains, alignments
    - JSON for metrics
    - Plain text for summary
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Iterable


# ---------------------------------------------------------------------------
# JSONL
# ---------------------------------------------------------------------------

def write_jsonl(path: Path, records: Iterable[dict[str, Any]]) -> None:
    """Write a sequence of dicts to a JSON Lines file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        for rec in records:
            fh.write(json.dumps(rec) + "\n")


def read_jsonl(path: Path) -> list[dict[str, Any]]:
    """Read all records from a JSON Lines file."""
    if not path.exists():
        raise FileNotFoundError(f"JSONL file not found: {path}")
    records = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                records.append(json.loads(line))
    return records


# ---------------------------------------------------------------------------
# JSON
# ---------------------------------------------------------------------------

def write_json(path: Path, data: Any, indent: int = 2) -> None:
    """Write a dict or list to a JSON file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(data, fh, indent=indent)


def read_json(path: Path) -> Any:
    """Load a JSON file."""
    with open(path) as fh:
        return json.load(fh)


# ---------------------------------------------------------------------------
# Summary text
# ---------------------------------------------------------------------------

def write_summary(path: Path, lines: list[str]) -> None:
    """Write a summary text file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# Serialisers for pipeline objects
# ---------------------------------------------------------------------------

def chain_to_dict(read_id: str, chain_idx: int, chain) -> dict[str, Any]:
    """Serialise a Chain object to a plain dict for JSONL output."""
    from src.chaining import Chain
    c: Chain = chain
    return {
        "read_id": read_id,
        "chain_idx": chain_idx,
        "score": round(c.score, 4),
        "ref_start": c.ref_start,
        "ref_end": c.ref_end,
        "query_start": c.query_start,
        "query_end": c.query_end,
        "n_anchors": c.n_anchors,
        "is_primary": c.is_primary,
        "mapq": c.mapq,
    }


def alignment_to_dict(read_id: str, chain_idx: int, aln) -> dict[str, Any]:
    """Serialise an AlignmentResult to a plain dict."""
    from src.alignment import AlignmentResult
    a: AlignmentResult = aln
    return {
        "read_id": read_id,
        "chain_idx": chain_idx,
        "score": a.score,
        "ref_start": a.ref_start,
        "ref_end": a.ref_end,
        "query_start": a.query_start,
        "query_end": a.query_end,
        "percent_identity": round(a.percent_identity, 4),
        "cigar": a.cigar,
        "n_dp_cells": a.n_dp_cells,
    }


def anchor_batch_to_dict(read_id: str, anchors: list) -> dict[str, Any]:
    """Serialise the anchor list for a read to a plain dict."""
    return {
        "read_id": read_id,
        "n_anchors": len(anchors),
        "anchors": [
            {"ref_pos": a.ref_pos, "query_pos": a.query_pos, "span": a.span}
            for a in anchors
        ],
    }
