"""
src/plotting.py — Generate analysis plots for pipeline metrics.

Produces:
  - timing_plot.png      Stage-wise timing bar chart
  - bucket_histogram.png Reference index bucket-size histogram
  - accuracy_plot.png    Mapping accuracy summary
"""

from __future__ import annotations

from pathlib import Path

from config import Config
from src.benchmarking import PipelineMetrics
from src.index_builder import ReferenceIndex


def plot_timing(metrics: PipelineMetrics, output_path: Path) -> None:
    """Bar chart of time spent in each pipeline stage."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("[plotting] matplotlib not available; skipping timing plot.")
        return

    stages = [
        ("Minimizer\nExtract", metrics.t_minimizer_extract.total_seconds),
        ("Seed\nLookup", metrics.t_seed_lookup.total_seconds),
        ("Filter", metrics.t_filter.total_seconds),
        ("Anchor\nBuild", metrics.t_anchor.total_seconds),
        ("Chaining", metrics.t_chaining.total_seconds),
        ("Chain\nSelect", metrics.t_chain_select.total_seconds),
        ("MAPQ", metrics.t_mapq.total_seconds),
        ("Alignment", metrics.t_alignment.total_seconds),
    ]
    names = [s[0] for s in stages]
    times = [s[1] for s in stages]

    fig, ax = plt.subplots(figsize=(10, 5))
    bars = ax.bar(names, times, color="steelblue", edgecolor="black", linewidth=0.5)
    ax.set_xlabel("Pipeline Stage")
    ax.set_ylabel("Wall-clock time (seconds)")
    ax.set_title("Stage-wise Pipeline Timing")
    ax.bar_label(bars, fmt="%.2f", padding=3, fontsize=8)
    plt.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=150)
    plt.close()
    print(f"[plotting] Timing plot saved to {output_path}")


def plot_bucket_histogram(index: ReferenceIndex, output_path: Path, cfg: Config) -> None:
    """Histogram of reference index bucket sizes."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("[plotting] matplotlib not available; skipping bucket histogram.")
        return

    sizes = index.bucket_sizes()
    cap = cfg.plot_max_bucket_size
    capped = [min(s, cap) for s in sizes]

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.hist(capped, bins=50, color="coral", edgecolor="black", linewidth=0.3)
    ax.set_xlabel(f"Bucket size (capped at {cap})")
    ax.set_ylabel("Number of minimizers")
    ax.set_title("Reference Index Bucket Size Distribution")
    ax.set_yscale("log")
    plt.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=150)
    plt.close()
    print(f"[plotting] Bucket histogram saved to {output_path}")


def plot_accuracy(metrics: PipelineMetrics, output_path: Path) -> None:
    """Bar chart summarising mapping accuracy."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("[plotting] matplotlib not available; skipping accuracy plot.")
        return

    total = metrics.total_reads_with_primary
    correct = metrics.correct_primary_mappings
    incorrect = total - correct
    unmapped = metrics.n_reads_processed - total

    labels = ["Correct", "Incorrect\nMapped", "Unmapped"]
    values = [correct, incorrect, unmapped]
    colors = ["#4caf50", "#f44336", "#9e9e9e"]

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    # Stacked bar
    ax = axes[0]
    ax.bar(["Reads"], [correct], color=colors[0], label="Correct")
    ax.bar(["Reads"], [incorrect], bottom=[correct], color=colors[1], label="Incorrect")
    ax.bar(["Reads"], [unmapped], bottom=[correct + incorrect], color=colors[2], label="Unmapped")
    ax.set_ylabel("Number of reads")
    ax.set_title("Mapping Outcome")
    ax.legend()

    # Metrics summary
    ax2 = axes[1]
    ax2.axis("off")
    summary_text = (
        f"Total reads:        {metrics.n_reads_processed:,}\n"
        f"Mapped (primary):   {total:,}\n"
        f"Correct mappings:   {correct:,}\n"
        f"Recall:             {metrics.recall:.1%}\n"
        f"Mean start error:   {metrics.mean_start_error:.1f} bp\n"
        f"Mean end error:     {metrics.mean_end_error:.1f} bp\n"
        f"Mean identity:      {metrics.mean_identity:.1%}\n"
        f"\nThroughput:\n"
        f"  Reads/sec:        {metrics.throughput_reads_per_sec():,.1f}\n"
        f"  Bases/sec:        {metrics.throughput_bases_per_sec():,.0f}\n"
    )
    ax2.text(0.05, 0.95, summary_text, transform=ax2.transAxes,
             fontsize=10, verticalalignment="top", fontfamily="monospace",
             bbox=dict(boxstyle="round", facecolor="lightgray", alpha=0.5))

    plt.suptitle("Mapping Accuracy Summary", fontsize=13, fontweight="bold")
    plt.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=150)
    plt.close()
    print(f"[plotting] Accuracy plot saved to {output_path}")
