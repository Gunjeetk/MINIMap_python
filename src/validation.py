"""
src/validation.py — Validate pipeline output against ground truth.

For each read, the best primary chain is compared to the known true
reference interval.  A mapping is "correct" if its reference interval
overlaps the true interval within a configurable tolerance.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from config import Config
from src.chaining import Chain
from src.data_generation import GroundTruthRecord


# ---------------------------------------------------------------------------
# Per-read validation record
# ---------------------------------------------------------------------------

@dataclass
class ReadValidation:
    """Validation result for a single read.

    Attributes
    ----------
    read_id:
        Read identifier.
    true_start, true_end:
        Ground-truth reference interval.
    mapped_start, mapped_end:
        Best primary chain reference interval (or -1 if unmapped).
    is_correct:
        True if the mapping is within tolerance of the true locus.
    start_error, end_error:
        Absolute difference between mapped and true coordinates.
    identity:
        Percent identity from alignment (0.0 if unmapped).
    """

    read_id: str
    true_start: int
    true_end: int
    mapped_start: int = -1
    mapped_end: int = -1
    is_correct: bool = False
    start_error: int = -1
    end_error: int = -1
    identity: float = 0.0


def validate_read(
    read_id: str,
    truth: GroundTruthRecord,
    chains: list[Chain],
    identity: float,
    cfg: Config,
) -> ReadValidation:
    """Validate one read's mapping against its ground truth.

    Parameters
    ----------
    read_id:
        Read identifier.
    truth:
        Ground truth record.
    chains:
        Chains produced for this read (sorted by score).
    identity:
        Percent identity from the best alignment (0.0 if no alignment).
    cfg:
        Config (provides correct_locus_tolerance).

    Returns
    -------
    ReadValidation object.
    """
    result = ReadValidation(
        read_id=read_id,
        true_start=truth.true_start,
        true_end=truth.true_end,
        identity=identity,
    )

    primary_chains = [c for c in chains if c.is_primary]
    if not primary_chains:
        return result

    best = primary_chains[0]
    result.mapped_start = best.ref_start
    result.mapped_end = best.ref_end
    result.start_error = abs(best.ref_start - truth.true_start)
    result.end_error = abs(best.ref_end - truth.true_end)

    tol = cfg.correct_locus_tolerance
    result.is_correct = (
        result.start_error <= tol and result.end_error <= tol
    )

    return result


def summarise_validation(
    validations: list[ReadValidation],
) -> dict[str, float | int]:
    """Compute aggregate accuracy statistics over all reads.

    Returns
    -------
    Dict with keys:
        total_reads, mapped_reads, correct_mappings, recall,
        mean_start_error, mean_end_error, mean_identity.
    """
    total = len(validations)
    mapped = [v for v in validations if v.mapped_start >= 0]
    correct = [v for v in mapped if v.is_correct]

    recall = len(correct) / total if total > 0 else 0.0

    errors_start = [v.start_error for v in correct]
    errors_end = [v.end_error for v in correct]
    identities = [v.identity for v in mapped if v.identity > 0]

    mean_se = sum(errors_start) / len(errors_start) if errors_start else 0.0
    mean_ee = sum(errors_end) / len(errors_end) if errors_end else 0.0
    mean_id = sum(identities) / len(identities) if identities else 0.0

    return {
        "total_reads": total,
        "mapped_reads": len(mapped),
        "correct_mappings": len(correct),
        "recall": round(recall, 4),
        "mean_start_error": round(mean_se, 2),
        "mean_end_error": round(mean_ee, 2),
        "mean_identity": round(mean_id, 4),
    }
