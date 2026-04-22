"""
config.py — Central configuration for the Minimap2-style mapper.

All tunable parameters live here. Pass a Config object through the pipeline
rather than using module-level globals.
"""

from dataclasses import dataclass, field
from pathlib import Path


# ---------------------------------------------------------------------------
# Directory layout
# ---------------------------------------------------------------------------

PROJECT_ROOT = Path(__file__).parent
SYNTHETIC_DATA_DIR = PROJECT_ROOT / "synthetic_data"
OUTPUTS_DIR = PROJECT_ROOT / "outputs"


# ---------------------------------------------------------------------------
# Config dataclass
# ---------------------------------------------------------------------------

@dataclass
class Config:
    """Master configuration object for all pipeline stages."""

    # ---- Paths ----
    project_root: Path = field(default_factory=lambda: PROJECT_ROOT)
    synthetic_data_dir: Path = field(default_factory=lambda: SYNTHETIC_DATA_DIR)
    outputs_dir: Path = field(default_factory=lambda: OUTPUTS_DIR)

    # Derived paths (set post-init)
    ref_fasta: Path = field(init=False)
    reads_fastq: Path = field(init=False)
    ground_truth_json: Path = field(init=False)
    index_pkl: Path = field(init=False)
    index_meta_json: Path = field(init=False)
    minimizer_freq_tsv: Path = field(init=False)

    anchors_jsonl: Path = field(init=False)
    chains_jsonl: Path = field(init=False)
    alignments_jsonl: Path = field(init=False)
    metrics_json: Path = field(init=False)
    summary_txt: Path = field(init=False)

    # ---- Reproducibility ----
    random_seed: int = 42

    # ---- Reference generation ----
    ref_length: int = 10_000_000          # 10 Mb
    ref_fraction_random: float = 0.70
    ref_fraction_repeat: float = 0.15
    ref_fraction_low_complexity: float = 0.10
    ref_fraction_tandem: float = 0.05
    repeat_segment_length: int = 500
    tandem_unit_length: int = 50

    # ---- Read generation ----
    num_reads: int = 20_000
    read_length_mean: int = 10_000
    read_length_min: int = 2_000
    read_length_max: int = 30_000
    strand_randomize: bool = True

    # Error model
    sub_rate: float = 0.050
    ins_rate: float = 0.035
    del_rate: float = 0.035

    # ---- Minimizer parameters ----
    kmer_k: int = 15
    window_w: int = 10

    # ---- Repetitive minimizer filtering ----
    max_occurrence: int = 500   # filter minimizers appearing more than this many times

    # ---- Chaining DP ----
    chain_max_predecessors: int = 50    # bounded predecessor search window (h)
    chain_max_ref_gap: int = 50_000     # max reference gap between consecutive anchors
    chain_max_query_gap: int = 50_000   # max query gap between consecutive anchors
    chain_min_score: float = 40.0       # minimum chain score to keep
    chain_min_anchors: int = 3          # minimum anchors per chain

    # ---- Chain selection ----
    secondary_overlap_fraction: float = 0.50  # secondary if overlap >= this fraction

    # ---- Alignment (banded Smith-Waterman style) ----
    align_match_score: int = 2
    align_mismatch_score: int = -4
    align_gap_open: int = -4
    align_gap_extend: int = -2
    align_band_width: int = 100         # banded DP half-width

    # ---- Validation ----
    correct_locus_tolerance: int = 500  # nt tolerance for calling a mapping "correct"

    # ---- Plotting ----
    plot_max_bucket_size: int = 200     # x-axis cap for bucket histogram

    def __post_init__(self) -> None:
        sd = self.synthetic_data_dir
        od = self.outputs_dir

        self.ref_fasta = sd / "synthetic_ref.fa"
        self.reads_fastq = sd / "synthetic_reads.fastq"
        self.ground_truth_json = sd / "ground_truth.json"
        self.index_pkl = sd / "reference_index.pkl"
        self.index_meta_json = sd / "reference_index_meta.json"
        self.minimizer_freq_tsv = sd / "minimizer_frequency.tsv"

        self.anchors_jsonl = od / "anchors.jsonl"
        self.chains_jsonl = od / "chains.jsonl"
        self.alignments_jsonl = od / "alignments.jsonl"
        self.metrics_json = od / "metrics.json"
        self.summary_txt = od / "summary.txt"

        # Ensure directories exist
        sd.mkdir(parents=True, exist_ok=True)
        od.mkdir(parents=True, exist_ok=True)

    def validate(self) -> None:
        """Raise ValueError if any parameter is out of range."""
        assert 1 <= self.kmer_k <= 28, "k must be in [1, 28]"
        assert 1 <= self.window_w, "w must be >= 1"
        assert 0.0 <= self.sub_rate <= 1.0
        assert 0.0 <= self.ins_rate <= 1.0
        assert 0.0 <= self.del_rate <= 1.0
        assert self.num_reads > 0
        assert self.ref_length > 0
        total_fraction = (
            self.ref_fraction_random
            + self.ref_fraction_repeat
            + self.ref_fraction_low_complexity
            + self.ref_fraction_tandem
        )
        if abs(total_fraction - 1.0) > 1e-6:
            raise ValueError(
                f"Reference composition fractions must sum to 1.0, got {total_fraction}"
            )


# Singleton default config (can be overridden by CLI)
DEFAULT_CONFIG = Config()
