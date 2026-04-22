"""
src/index_io.py — Serialise and load the ReferenceIndex to/from disk.

We use Python's pickle for speed in v1.  The JSON metadata file is
human-readable and can be inspected without loading the full index.
"""

from __future__ import annotations

import json
import pickle
from pathlib import Path

from src.index_builder import ReferenceIndex


# ---------------------------------------------------------------------------
# Serialisation
# ---------------------------------------------------------------------------

def save_index(index: ReferenceIndex, pkl_path: Path, meta_path: Path) -> None:
    """Persist the index to disk.

    Parameters
    ----------
    index:
        The built ReferenceIndex.
    pkl_path:
        Path for the binary pickle file containing the full index.
    meta_path:
        Path for the human-readable JSON metadata file.
    """
    pkl_path.parent.mkdir(parents=True, exist_ok=True)
    meta_path.parent.mkdir(parents=True, exist_ok=True)

    # Full index (includes table and freq_table)
    with open(pkl_path, "wb") as fh:
        pickle.dump(index, fh, protocol=pickle.HIGHEST_PROTOCOL)

    # Metadata (statistics only, no table)
    meta = {
        "k": index.k,
        "w": index.w,
        "ref_length": index.ref_length,
        "total_minimizers": index.total_minimizers,
        "distinct_minimizers": index.distinct_minimizers,
        "average_bucket_size": round(index.average_bucket_size(), 4),
        "max_bucket_size": index.max_bucket_size(),
        "memory_estimate_bytes": index.memory_estimate_bytes(),
    }
    with open(meta_path, "w") as fh:
        json.dump(meta, fh, indent=2)


def load_index(pkl_path: Path) -> ReferenceIndex:
    """Load a previously saved ReferenceIndex from pickle."""
    if not pkl_path.exists():
        raise FileNotFoundError(
            f"Index file not found: {pkl_path}. Run 'build-index' first."
        )
    with open(pkl_path, "rb") as fh:
        index: ReferenceIndex = pickle.load(fh)
    return index


# ---------------------------------------------------------------------------
# Minimizer frequency TSV
# ---------------------------------------------------------------------------

def write_minimizer_frequency_tsv(index: ReferenceIndex, tsv_path: Path) -> None:
    """Write a TSV of (hash_val, count) sorted by descending count."""
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    rows = sorted(index.freq_table.items(), key=lambda kv: -kv[1])
    with open(tsv_path, "w") as fh:
        fh.write("hash_val\tcount\n")
        for hv, cnt in rows:
            fh.write(f"{hv}\t{cnt}\n")
