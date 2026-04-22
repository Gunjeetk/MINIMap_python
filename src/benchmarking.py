"""
src/benchmarking.py — Stage-wise timing and workload counter collection.

Every pipeline stage is instrumented with a StageTimer context manager.
Counters are accumulated in a PipelineMetrics object.
"""

from __future__ import annotations

import time
from contextlib import contextmanager
from dataclasses import dataclass, field
from typing import Generator


# ---------------------------------------------------------------------------
# Stage timer
# ---------------------------------------------------------------------------

@dataclass
class StageTimer:
    """Accumulates wall-clock time for a named pipeline stage."""

    name: str
    total_seconds: float = 0.0
    n_calls: int = 0

    def add(self, elapsed: float) -> None:
        self.total_seconds += elapsed
        self.n_calls += 1

    @property
    def avg_seconds(self) -> float:
        return self.total_seconds / self.n_calls if self.n_calls > 0 else 0.0


@contextmanager
def timed(timer: StageTimer) -> Generator[None, None, None]:
    """Context manager that records elapsed time into *timer*."""
    t0 = time.perf_counter()
    try:
        yield
    finally:
        timer.add(time.perf_counter() - t0)


# ---------------------------------------------------------------------------
# Pipeline metrics accumulator
# ---------------------------------------------------------------------------

@dataclass
class PipelineMetrics:
    """Accumulates all instrumentation across the entire mapping run."""

    # Timers (seconds)
    t_indexing: StageTimer = field(default_factory=lambda: StageTimer("indexing"))
    t_minimizer_extract: StageTimer = field(default_factory=lambda: StageTimer("minimizer_extract"))
    t_seed_lookup: StageTimer = field(default_factory=lambda: StageTimer("seed_lookup"))
    t_filter: StageTimer = field(default_factory=lambda: StageTimer("filter"))
    t_anchor: StageTimer = field(default_factory=lambda: StageTimer("anchor"))
    t_chaining: StageTimer = field(default_factory=lambda: StageTimer("chaining"))
    t_chain_select: StageTimer = field(default_factory=lambda: StageTimer("chain_select"))
    t_mapq: StageTimer = field(default_factory=lambda: StageTimer("mapq"))
    t_alignment: StageTimer = field(default_factory=lambda: StageTimer("alignment"))
    t_total: StageTimer = field(default_factory=lambda: StageTimer("total"))

    # Workload counters (summed over all reads)
    n_reads_processed: int = 0
    n_bases_processed: int = 0

    n_query_minimizers_total: int = 0
    n_seeds_before_filter: int = 0
    n_seeds_after_filter: int = 0
    n_anchors_total: int = 0
    n_chains_total: int = 0
    n_primary_chains: int = 0
    n_secondary_chains: int = 0
    n_alignment_invocations: int = 0
    n_dp_cells_total: int = 0
    n_predecessor_checks: int = 0

    # Per-read averages (computed at end)
    avg_minimizers_per_read: float = 0.0
    avg_seeds_per_read: float = 0.0
    avg_anchors_per_read: float = 0.0
    avg_chains_per_read: float = 0.0

    # Index statistics (filled after index build)
    index_total_minimizers: int = 0
    index_distinct_minimizers: int = 0
    index_avg_bucket_size: float = 0.0
    index_max_bucket_size: int = 0
    index_memory_bytes: int = 0

    # Accuracy metrics (filled after validation)
    correct_primary_mappings: int = 0
    total_reads_with_primary: int = 0
    recall: float = 0.0
    mean_start_error: float = 0.0
    mean_end_error: float = 0.0
    mean_identity: float = 0.0

    def finalise(self) -> None:
        """Compute derived per-read averages."""
        n = self.n_reads_processed
        if n > 0:
            self.avg_minimizers_per_read = self.n_query_minimizers_total / n
            self.avg_seeds_per_read = self.n_seeds_after_filter / n
            self.avg_anchors_per_read = self.n_anchors_total / n
            self.avg_chains_per_read = self.n_chains_total / n

    def throughput_reads_per_sec(self) -> float:
        t = self.t_total.total_seconds
        return self.n_reads_processed / t if t > 0 else 0.0

    def throughput_bases_per_sec(self) -> float:
        t = self.t_total.total_seconds
        return self.n_bases_processed / t if t > 0 else 0.0

    def to_dict(self) -> dict:
        """Serialise all metrics to a flat dict."""
        timers = {
            "time_indexing_s": self.t_indexing.total_seconds,
            "time_minimizer_extract_s": self.t_minimizer_extract.total_seconds,
            "time_seed_lookup_s": self.t_seed_lookup.total_seconds,
            "time_filter_s": self.t_filter.total_seconds,
            "time_anchor_s": self.t_anchor.total_seconds,
            "time_chaining_s": self.t_chaining.total_seconds,
            "time_chain_select_s": self.t_chain_select.total_seconds,
            "time_mapq_s": self.t_mapq.total_seconds,
            "time_alignment_s": self.t_alignment.total_seconds,
            "time_total_s": self.t_total.total_seconds,
        }
        counters = {
            "n_reads_processed": self.n_reads_processed,
            "n_bases_processed": self.n_bases_processed,
            "n_query_minimizers_total": self.n_query_minimizers_total,
            "n_seeds_before_filter": self.n_seeds_before_filter,
            "n_seeds_after_filter": self.n_seeds_after_filter,
            "n_anchors_total": self.n_anchors_total,
            "n_chains_total": self.n_chains_total,
            "n_primary_chains": self.n_primary_chains,
            "n_secondary_chains": self.n_secondary_chains,
            "n_alignment_invocations": self.n_alignment_invocations,
            "n_dp_cells_total": self.n_dp_cells_total,
            "n_predecessor_checks": self.n_predecessor_checks,
            "avg_minimizers_per_read": round(self.avg_minimizers_per_read, 2),
            "avg_seeds_per_read": round(self.avg_seeds_per_read, 2),
            "avg_anchors_per_read": round(self.avg_anchors_per_read, 2),
            "avg_chains_per_read": round(self.avg_chains_per_read, 2),
        }
        index = {
            "index_total_minimizers": self.index_total_minimizers,
            "index_distinct_minimizers": self.index_distinct_minimizers,
            "index_avg_bucket_size": round(self.index_avg_bucket_size, 4),
            "index_max_bucket_size": self.index_max_bucket_size,
            "index_memory_bytes": self.index_memory_bytes,
        }
        accuracy = {
            "correct_primary_mappings": self.correct_primary_mappings,
            "total_reads_with_primary": self.total_reads_with_primary,
            "recall": round(self.recall, 4),
            "mean_start_error": round(self.mean_start_error, 2),
            "mean_end_error": round(self.mean_end_error, 2),
            "mean_identity": round(self.mean_identity, 4),
        }
        throughput = {
            "reads_per_sec": round(self.throughput_reads_per_sec(), 2),
            "bases_per_sec": round(self.throughput_bases_per_sec(), 2),
        }
        return {**timers, **counters, **index, **accuracy, **throughput}
