"""
src/data_generation.py — Synthetic reference genome and long-read generation.

Reference composition (configurable fractions):
  - Random sequence
  - Repetitive copied segments
  - Low-complexity regions (runs of short k-mers)
  - Structured tandem repeats

Read generation:
  - Sample start positions from reference
  - Apply error model (substitution, insertion, deletion)
  - Track ground truth per read
"""

from __future__ import annotations

import json
import random
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Optional

from config import Config


# ---------------------------------------------------------------------------
# Data types
# ---------------------------------------------------------------------------

@dataclass
class ReadMutation:
    """A single mutation applied during read generation."""

    mut_type: str       # "sub", "ins", "del"
    ref_pos: int        # position in the reference segment
    original: str       # original base(s)
    mutated: str        # resulting base(s); empty string for deletion


@dataclass
class GroundTruthRecord:
    """Complete ground-truth annotation for one synthetic read."""

    read_id: str
    true_start: int         # 0-based start in reference
    true_end: int           # exclusive end in reference (before mutations)
    strand: int             # 0 = forward, 1 = reverse complement
    ref_segment: str        # original reference segment (pre-mutation)
    mutations: list[ReadMutation] = field(default_factory=list)


# ---------------------------------------------------------------------------
# Reference generation
# ---------------------------------------------------------------------------

ALPHABET = "ACGT"
LOW_COMPLEXITY_UNITS = ["AC", "AG", "AT", "CA", "CG", "CT", "GA", "GC", "GT", "TA", "TC", "TG"]


def _random_sequence(length: int, rng: random.Random) -> str:
    """Generate a uniformly random DNA sequence."""
    return "".join(rng.choice(ALPHABET) for _ in range(length))


def _repetitive_segment(unit: str, total_length: int, rng: random.Random) -> str:
    """Generate a region by copying a random unit with mild variation."""
    result = []
    while len(result) < total_length:
        # Occasionally mutate the copy slightly (1% substitution)
        chunk = list(unit)
        for i in range(len(chunk)):
            if rng.random() < 0.01:
                chunk[i] = rng.choice(ALPHABET)
        result.extend(chunk)
    return "".join(result[:total_length])


def _low_complexity_segment(length: int, rng: random.Random) -> str:
    """Generate a low-complexity region (short di/tri-nucleotide repeats)."""
    unit = rng.choice(LOW_COMPLEXITY_UNITS)
    return _repetitive_segment(unit, length, rng)


def _tandem_repeat_segment(unit_len: int, total_length: int, rng: random.Random) -> str:
    """Generate a structured tandem repeat with a fixed unit."""
    unit = _random_sequence(unit_len, rng)
    return _repetitive_segment(unit, total_length, rng)


def generate_reference(cfg: Config, rng: random.Random) -> str:
    """Build a synthetic reference genome of cfg.ref_length bases.

    The reference is constructed by placing segments of each composition type
    in shuffled positions, then assembling them into the final string.

    Returns
    -------
    DNA string of length cfg.ref_length.
    """
    L = cfg.ref_length

    # Segment lengths (integer fractions of total length)
    len_random = int(L * cfg.ref_fraction_random)
    len_repeat = int(L * cfg.ref_fraction_repeat)
    len_low_complex = int(L * cfg.ref_fraction_low_complexity)
    len_tandem = L - len_random - len_repeat - len_low_complex  # absorb rounding

    # Build segment pool
    segments: list[str] = []

    # Random segments (several chunks)
    n_random_chunks = max(1, len_random // 50_000)
    chunk_size = len_random // n_random_chunks
    for _ in range(n_random_chunks - 1):
        segments.append(_random_sequence(chunk_size, rng))
    segments.append(_random_sequence(len_random - chunk_size * (n_random_chunks - 1), rng))

    # Repetitive segments (copy a pool of "repeat units" at multiple locations)
    repeat_unit_len = cfg.repeat_segment_length
    n_repeat_units = max(1, len_repeat // (repeat_unit_len * 5))
    repeat_units = [_random_sequence(repeat_unit_len, rng) for _ in range(n_repeat_units)]
    remaining_repeat = len_repeat
    while remaining_repeat > 0:
        unit = rng.choice(repeat_units)
        seg_len = min(repeat_unit_len * rng.randint(3, 20), remaining_repeat)
        segments.append(_repetitive_segment(unit, seg_len, rng))
        remaining_repeat -= seg_len

    # Low-complexity segments
    remaining_lc = len_low_complex
    while remaining_lc > 0:
        seg_len = min(rng.randint(200, 2000), remaining_lc)
        segments.append(_low_complexity_segment(seg_len, rng))
        remaining_lc -= seg_len

    # Tandem repeat segments
    remaining_tandem = len_tandem
    while remaining_tandem > 0:
        seg_len = min(rng.randint(500, 5000), remaining_tandem)
        segments.append(_tandem_repeat_segment(cfg.tandem_unit_length, seg_len, rng))
        remaining_tandem -= seg_len

    # Shuffle and concatenate
    rng.shuffle(segments)
    reference = "".join(segments)

    # Trim or pad to exact length
    if len(reference) > L:
        reference = reference[:L]
    elif len(reference) < L:
        reference += _random_sequence(L - len(reference), rng)

    assert len(reference) == L, f"Reference length mismatch: {len(reference)} vs {L}"
    return reference


# ---------------------------------------------------------------------------
# Read generation
# ---------------------------------------------------------------------------

def _rc(seq: str) -> str:
    """Return the reverse complement of a DNA string."""
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    return "".join(comp.get(b, "N") for b in reversed(seq))


def _sample_read_length(cfg: Config, rng: random.Random) -> int:
    """Sample read length from a log-normal-like distribution clamped to [min, max]."""
    import math

    mean = cfg.read_length_mean
    lo = cfg.read_length_min
    hi = cfg.read_length_max

    # Use a normal distribution centred on log(mean) to get log-normal behaviour
    mu = math.log(mean)
    sigma = 0.5
    length = int(math.exp(rng.gauss(mu, sigma)))
    return max(lo, min(hi, length))


def _apply_error_model(
    segment: str,
    cfg: Config,
    rng: random.Random,
) -> tuple[str, list[ReadMutation]]:
    """Apply substitution, insertion, and deletion errors to a reference segment.

    Parameters
    ----------
    segment:
        Original reference segment (forward strand).
    cfg:
        Config object carrying error rates.
    rng:
        Random number generator.

    Returns
    -------
    (mutated_sequence, list_of_mutations)
    """
    result: list[str] = []
    mutations: list[ReadMutation] = []
    i = 0  # position in original segment

    while i < len(segment):
        base = segment[i]
        r = rng.random()

        if r < cfg.sub_rate:
            # Substitution
            new_base = rng.choice([b for b in ALPHABET if b != base])
            mutations.append(ReadMutation("sub", i, base, new_base))
            result.append(new_base)
            i += 1

        elif r < cfg.sub_rate + cfg.ins_rate:
            # Insertion: insert a random base BEFORE current base
            ins_base = rng.choice(ALPHABET)
            mutations.append(ReadMutation("ins", i, "", ins_base))
            result.append(ins_base)
            # Do NOT advance i — we will also emit the original base
            # (insertion is *before* the current reference position)
            result.append(base)
            i += 1

        elif r < cfg.sub_rate + cfg.ins_rate + cfg.del_rate:
            # Deletion
            mutations.append(ReadMutation("del", i, base, ""))
            # Skip this base
            i += 1

        else:
            result.append(base)
            i += 1

    return "".join(result), mutations


def generate_reads(
    reference: str,
    cfg: Config,
    rng: random.Random,
) -> tuple[list[str], list[GroundTruthRecord]]:
    """Generate synthetic long reads from the reference.

    Parameters
    ----------
    reference:
        Full reference sequence.
    cfg:
        Configuration object.
    rng:
        Seeded random generator.

    Returns
    -------
    (reads, ground_truth_records)
        reads: list of read sequences (strings)
        ground_truth_records: one GroundTruthRecord per read
    """
    ref_len = len(reference)
    reads: list[str] = []
    truth_records: list[GroundTruthRecord] = []

    for read_idx in range(cfg.num_reads):
        read_id = f"read_{read_idx:06d}"

        # Sample read length
        read_len = _sample_read_length(cfg, rng)
        read_len = min(read_len, ref_len)

        # Sample start position
        max_start = ref_len - read_len
        if max_start <= 0:
            start = 0
        else:
            start = rng.randint(0, max_start)
        end = start + read_len

        # Extract reference segment
        ref_segment = reference[start:end]

        # Strand
        strand = 0
        if cfg.strand_randomize and rng.random() < 0.5:
            strand = 1

        template = _rc(ref_segment) if strand == 1 else ref_segment

        # Apply error model
        mutated_seq, mutations = _apply_error_model(template, cfg, rng)

        reads.append(mutated_seq)
        truth_records.append(
            GroundTruthRecord(
                read_id=read_id,
                true_start=start,
                true_end=end,
                strand=strand,
                ref_segment=ref_segment,
                mutations=mutations,
            )
        )

    return reads, truth_records


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def write_fasta(path: Path, name: str, sequence: str) -> None:
    """Write a single sequence to a FASTA file (60 bases per line)."""
    with open(path, "w") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(sequence), 60):
            fh.write(sequence[i : i + 60] + "\n")


def write_fastq(path: Path, reads: list[str], base_quality: int = 20) -> None:
    """Write reads to a FASTQ file with dummy quality scores."""
    qual_char = chr(base_quality + 33)  # Phred+33 encoding
    with open(path, "w") as fh:
        for i, seq in enumerate(reads):
            fh.write(f"@read_{i:06d}\n")
            fh.write(seq + "\n")
            fh.write("+\n")
            fh.write(qual_char * len(seq) + "\n")


def write_ground_truth(path: Path, records: list[GroundTruthRecord]) -> None:
    """Serialise ground truth records to JSON."""

    def _serialise(rec: GroundTruthRecord) -> dict:
        d = asdict(rec)
        # Convert mutation list of dicts already via asdict
        return d

    with open(path, "w") as fh:
        json.dump([_serialise(r) for r in records], fh, indent=2)


def load_ground_truth(path: Path) -> list[GroundTruthRecord]:
    """Load ground truth from JSON."""
    with open(path) as fh:
        raw = json.load(fh)
    records = []
    for d in raw:
        muts = [ReadMutation(**m) for m in d.pop("mutations")]
        records.append(GroundTruthRecord(**d, mutations=muts))
    return records


def load_fasta(path: Path) -> str:
    """Load the first sequence from a FASTA file."""
    lines = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if lines:
                    break
                continue
            lines.append(line)
    return "".join(lines)


def load_fastq(path: Path) -> list[str]:
    """Load all read sequences from a FASTQ file."""
    reads = []
    with open(path) as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline().rstrip()
            fh.readline()  # +
            fh.readline()  # quality
            reads.append(seq)
    return reads
