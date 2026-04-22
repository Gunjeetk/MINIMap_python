"""
main.py — CLI entry point for the Minimap2-style genomic mapper.

Usage:
    python main.py generate-data   # Stages 1-3: synthetic reference + reads + truth
    python main.py build-index     # Stage 4: build and serialise reference index
    python main.py map             # Stages 5-12: map reads, chain, align
    python main.py validate        # Stage 13: validate against ground truth
    python main.py report          # Generate plots and summary
    python main.py run-all         # Full end-to-end pipeline
"""

from __future__ import annotations

import argparse
import json
import random
import sys
import time

from config import Config
from src.alignment import align_regions
from src.anchors import build_anchors
from src.benchmarking import PipelineMetrics, timed
from src.chain_select import select_primary_secondary
from src.chaining import chain_anchors
from src.data_generation import (
    GroundTruthRecord,
    generate_reads,
    generate_reference,
    load_fasta,
    load_fastq,
    load_ground_truth,
    write_fasta,
    write_fastq,
    write_ground_truth,
)
from src.index_builder import build_index
from src.index_io import load_index, save_index, write_minimizer_frequency_tsv
from src.io_utils import (
    alignment_to_dict,
    anchor_batch_to_dict,
    chain_to_dict,
    write_json,
    write_jsonl,
    write_summary,
)
from src.mapq import assign_mapq
from src.plotting import plot_accuracy, plot_bucket_histogram, plot_timing
from src.seed_lookup import get_seeds_for_read
from src.validation import ReadValidation, summarise_validation, validate_read


# ---------------------------------------------------------------------------
# Subcommand: generate-data
# ---------------------------------------------------------------------------

def cmd_generate_data(cfg: Config) -> None:
    """Generate synthetic reference, reads, and ground truth."""
    print("=" * 60)
    print("[generate-data] Generating synthetic dataset")
    print(f"  Reference length : {cfg.ref_length:,} bp")
    print(f"  Number of reads  : {cfg.num_reads:,}")
    print(f"  Random seed      : {cfg.random_seed}")
    print("=" * 60)

    rng = random.Random(cfg.random_seed)

    print("[1/3] Generating reference...")
    t0 = time.perf_counter()
    reference = generate_reference(cfg, rng)
    print(f"      Done in {time.perf_counter()-t0:.2f}s  ({len(reference):,} bases)")

    write_fasta(cfg.ref_fasta, "synthetic_ref", reference)
    print(f"      Written to {cfg.ref_fasta}")

    print("[2/3] Generating reads...")
    t0 = time.perf_counter()
    reads, truth_records = generate_reads(reference, cfg, rng)
    print(f"      Done in {time.perf_counter()-t0:.2f}s  ({len(reads):,} reads)")

    write_fastq(cfg.reads_fastq, reads)
    print(f"      Written to {cfg.reads_fastq}")

    print("[3/3] Writing ground truth...")
    write_ground_truth(cfg.ground_truth_json, truth_records)
    print(f"      Written to {cfg.ground_truth_json}")

    print("\n[generate-data] Complete.")


# ---------------------------------------------------------------------------
# Subcommand: build-index
# ---------------------------------------------------------------------------

def cmd_build_index(cfg: Config) -> None:
    """Build and serialise the reference minimizer index."""
    print("=" * 60)
    print("[build-index] Building reference index")
    print(f"  k={cfg.kmer_k}, w={cfg.window_w}")
    print("=" * 60)

    print("[1/3] Loading reference...")
    reference = load_fasta(cfg.ref_fasta)
    print(f"      Loaded {len(reference):,} bases")

    print("[2/3] Extracting minimizers and building index...")
    t0 = time.perf_counter()
    index = build_index(reference, cfg)
    elapsed = time.perf_counter() - t0
    print(f"      Done in {elapsed:.2f}s")
    print(f"      Total minimizers   : {index.total_minimizers:,}")
    print(f"      Distinct minimizers: {index.distinct_minimizers:,}")
    print(f"      Avg bucket size    : {index.average_bucket_size():.2f}")
    print(f"      Max bucket size    : {index.max_bucket_size():,}")
    print(f"      Memory estimate    : {index.memory_estimate_bytes() / 1e6:.1f} MB")

    print("[3/3] Saving index...")
    save_index(index, cfg.index_pkl, cfg.index_meta_json)
    write_minimizer_frequency_tsv(index, cfg.minimizer_freq_tsv)
    print(f"      Index written to   {cfg.index_pkl}")
    print(f"      Meta written to    {cfg.index_meta_json}")
    print(f"      Freq TSV written to {cfg.minimizer_freq_tsv}")

    print("\n[build-index] Complete.")


# ---------------------------------------------------------------------------
# Subcommand: map
# ---------------------------------------------------------------------------

def cmd_map(cfg: Config) -> None:
    """Map all reads: seed lookup → chaining → alignment."""
    print("=" * 60)
    print("[map] Mapping reads")
    print("=" * 60)

    print("[load] Loading reference, reads, and index...")
    reference = load_fasta(cfg.ref_fasta)
    reads = load_fastq(cfg.reads_fastq)
    index = load_index(cfg.index_pkl)
    print(f"      {len(reads):,} reads loaded")

    metrics = PipelineMetrics()
    metrics.index_total_minimizers = index.total_minimizers
    metrics.index_distinct_minimizers = index.distinct_minimizers
    metrics.index_avg_bucket_size = index.average_bucket_size()
    metrics.index_max_bucket_size = index.max_bucket_size()
    metrics.index_memory_bytes = index.memory_estimate_bytes()

    # Limit alignment to primary chains only for speed
    MAX_ALIGNMENTS_PER_READ = 1  # align best primary chain only in v1

    anchor_records: list[dict] = []
    chain_records: list[dict] = []
    align_records: list[dict] = []

    print(f"[map] Processing {len(reads):,} reads...")
    t_total_start = time.perf_counter()
    report_every = max(1, len(reads) // 20)

    for read_idx, read in enumerate(reads):
        if read_idx % report_every == 0:
            pct = 100 * read_idx / len(reads)
            print(f"      {read_idx:,}/{len(reads):,} ({pct:.0f}%)")

        read_id = f"read_{read_idx:06d}"
        metrics.n_reads_processed += 1
        metrics.n_bases_processed += len(read)

        # ---- Stage 6–8: seeds ----
        with timed(metrics.t_minimizer_extract):
            pass  # measured together with seed lookup below
        with timed(metrics.t_seed_lookup):
            seeds, n_q_mins, n_filtered = get_seeds_for_read(read, index, cfg)

        metrics.n_query_minimizers_total += n_q_mins
        n_raw = len(seeds) + n_filtered
        metrics.n_seeds_before_filter += n_raw
        metrics.n_seeds_after_filter += len(seeds)

        # ---- Stage 9: anchors ----
        with timed(metrics.t_anchor):
            anchors = build_anchors(seeds)

        metrics.n_anchors_total += len(anchors)
        # Write anchor summary (write only first 1000 reads to keep file size sane)
        if read_idx < 1000:
            anchor_records.append(anchor_batch_to_dict(read_id, anchors))

        if not anchors:
            continue

        # ---- Stage 10: chaining ----
        with timed(metrics.t_chaining):
            chains, n_pred_checks = chain_anchors(anchors, cfg)

        metrics.n_predecessor_checks += n_pred_checks
        metrics.n_chains_total += len(chains)

        if not chains:
            continue

        # ---- Stage 11: primary/secondary selection ----
        with timed(metrics.t_chain_select):
            chains = select_primary_secondary(chains, cfg)

        # ---- Stage 11b: MAPQ ----
        with timed(metrics.t_mapq):
            assign_mapq(chains)

        primary_count = sum(1 for c in chains if c.is_primary)
        secondary_count = len(chains) - primary_count
        metrics.n_primary_chains += primary_count
        metrics.n_secondary_chains += secondary_count

        # Write chain records (first 1000 reads only)
        if read_idx < 1000:
            for ci, c in enumerate(chains[:5]):  # top 5 chains
                chain_records.append(chain_to_dict(read_id, ci, c))

        # ---- Stage 12: alignment ----
        primary_chains = [c for c in chains if c.is_primary]
        best_identity = 0.0
        for ci, chain in enumerate(primary_chains[:MAX_ALIGNMENTS_PER_READ]):
            with timed(metrics.t_alignment):
                aln = align_regions(
                    reference,
                    read,
                    chain.ref_start,
                    chain.ref_end,
                    chain.query_start,
                    chain.query_end,
                    cfg,
                )
            metrics.n_alignment_invocations += 1
            metrics.n_dp_cells_total += aln.n_dp_cells
            best_identity = max(best_identity, aln.percent_identity)

            if read_idx < 1000:
                align_records.append(alignment_to_dict(read_id, ci, aln))

    metrics.t_total.add(time.perf_counter() - t_total_start)
    metrics.finalise()

    print(f"\n[map] Finished {metrics.n_reads_processed:,} reads in "
          f"{metrics.t_total.total_seconds:.1f}s")
    print(f"      Throughput: {metrics.throughput_reads_per_sec():.1f} reads/s  "
          f"({metrics.throughput_bases_per_sec():,.0f} bases/s)")

    # Write outputs
    print("[map] Writing output files...")
    write_jsonl(cfg.anchors_jsonl, anchor_records)
    write_jsonl(cfg.chains_jsonl, chain_records)
    write_jsonl(cfg.alignments_jsonl, align_records)

    # Save metrics (will be enriched by validate)
    write_json(cfg.metrics_json, metrics.to_dict())

    print(f"      anchors  -> {cfg.anchors_jsonl}")
    print(f"      chains   -> {cfg.chains_jsonl}")
    print(f"      alignments -> {cfg.alignments_jsonl}")
    print(f"      metrics  -> {cfg.metrics_json}")
    print("\n[map] Complete.")


# ---------------------------------------------------------------------------
# Subcommand: validate
# ---------------------------------------------------------------------------

def cmd_validate(cfg: Config) -> None:
    """Validate mapped chains against ground truth."""
    print("=" * 60)
    print("[validate] Validating against ground truth")
    print("=" * 60)

    print("[load] Loading data...")
    truth_records = load_ground_truth(cfg.ground_truth_json)
    reads = load_fastq(cfg.reads_fastq)
    reference = load_fasta(cfg.ref_fasta)
    index = load_index(cfg.index_pkl)

    metrics = PipelineMetrics()
    metrics.index_total_minimizers = index.total_minimizers
    metrics.index_distinct_minimizers = index.distinct_minimizers
    metrics.index_avg_bucket_size = index.average_bucket_size()
    metrics.index_max_bucket_size = index.max_bucket_size()
    metrics.index_memory_bytes = index.memory_estimate_bytes()

    print(f"      {len(reads):,} reads, {len(truth_records):,} truth records")

    validations: list[ReadValidation] = []
    identities: list[float] = []

    t0 = time.perf_counter()
    for read_idx, (read, truth) in enumerate(zip(reads, truth_records)):
        read_id = truth.read_id
        metrics.n_reads_processed += 1
        metrics.n_bases_processed += len(read)

        seeds, n_q_mins, n_filtered = get_seeds_for_read(read, index, cfg)
        anchors = build_anchors(seeds)

        identity = 0.0
        chains = []
        if anchors:
            chains, _ = chain_anchors(anchors, cfg)
        if chains:
            chains = select_primary_secondary(chains, cfg)
            assign_mapq(chains)
            primary = [c for c in chains if c.is_primary]
            if primary:
                aln = align_regions(
                    reference, read,
                    primary[0].ref_start, primary[0].ref_end,
                    primary[0].query_start, primary[0].query_end,
                    cfg,
                )
                identity = aln.percent_identity
                identities.append(identity)

        val = validate_read(read_id, truth, chains, identity, cfg)
        validations.append(val)

    elapsed = time.perf_counter() - t0
    summary = summarise_validation(validations)

    metrics.correct_primary_mappings = int(summary["correct_mappings"])
    metrics.total_reads_with_primary = int(summary["mapped_reads"])
    metrics.recall = summary["recall"]
    metrics.mean_start_error = summary["mean_start_error"]
    metrics.mean_end_error = summary["mean_end_error"]
    metrics.mean_identity = summary["mean_identity"]

    print(f"\n[validate] Results (elapsed: {elapsed:.1f}s):")
    for k, v in summary.items():
        print(f"      {k:<25} {v}")

    # Update metrics file with accuracy
    existing_metrics = {}
    if cfg.metrics_json.exists():
        with open(cfg.metrics_json) as fh:
            existing_metrics = json.load(fh)
    existing_metrics.update({
        "correct_primary_mappings": metrics.correct_primary_mappings,
        "total_reads_with_primary": metrics.total_reads_with_primary,
        "recall": metrics.recall,
        "mean_start_error": metrics.mean_start_error,
        "mean_end_error": metrics.mean_end_error,
        "mean_identity": metrics.mean_identity,
    })
    write_json(cfg.metrics_json, existing_metrics)
    print(f"\n      metrics updated -> {cfg.metrics_json}")
    print("\n[validate] Complete.")


# ---------------------------------------------------------------------------
# Subcommand: report
# ---------------------------------------------------------------------------

def cmd_report(cfg: Config) -> None:
    """Generate plots and summary text."""
    print("=" * 60)
    print("[report] Generating plots and summary")
    print("=" * 60)

    # Load metrics
    if not cfg.metrics_json.exists():
        print("ERROR: metrics.json not found. Run 'map' and 'validate' first.")
        sys.exit(1)

    with open(cfg.metrics_json) as fh:
        metrics_dict = json.load(fh)

    # Load index for bucket histogram
    index = load_index(cfg.index_pkl)

    # Reconstruct a PipelineMetrics-like object for plotting
    m = PipelineMetrics()
    m.n_reads_processed = metrics_dict.get("n_reads_processed", 0)
    m.correct_primary_mappings = metrics_dict.get("correct_primary_mappings", 0)
    m.total_reads_with_primary = metrics_dict.get("total_reads_with_primary", 0)
    m.recall = metrics_dict.get("recall", 0.0)
    m.mean_start_error = metrics_dict.get("mean_start_error", 0.0)
    m.mean_end_error = metrics_dict.get("mean_end_error", 0.0)
    m.mean_identity = metrics_dict.get("mean_identity", 0.0)
    m.t_minimizer_extract.total_seconds = metrics_dict.get("time_minimizer_extract_s", 0)
    m.t_seed_lookup.total_seconds = metrics_dict.get("time_seed_lookup_s", 0)
    m.t_filter.total_seconds = metrics_dict.get("time_filter_s", 0)
    m.t_anchor.total_seconds = metrics_dict.get("time_anchor_s", 0)
    m.t_chaining.total_seconds = metrics_dict.get("time_chaining_s", 0)
    m.t_chain_select.total_seconds = metrics_dict.get("time_chain_select_s", 0)
    m.t_mapq.total_seconds = metrics_dict.get("time_mapq_s", 0)
    m.t_alignment.total_seconds = metrics_dict.get("time_alignment_s", 0)
    m.t_total.total_seconds = metrics_dict.get("time_total_s", 1)

    plot_timing(m, cfg.outputs_dir / "timing_plot.png")
    plot_bucket_histogram(index, cfg.outputs_dir / "bucket_histogram.png", cfg)
    plot_accuracy(m, cfg.outputs_dir / "accuracy_plot.png")

    # Summary text
    lines = [
        "=" * 60,
        "Minimap2-Style Mapper — Pipeline Summary",
        "=" * 60,
        "",
        "INDEX STATISTICS",
        f"  Total minimizers   : {metrics_dict.get('index_total_minimizers', 'N/A'):,}" if isinstance(metrics_dict.get('index_total_minimizers'), int) else f"  Total minimizers   : {metrics_dict.get('index_total_minimizers', 'N/A')}",
        f"  Distinct minimizers: {metrics_dict.get('index_distinct_minimizers', 'N/A')}",
        f"  Avg bucket size    : {metrics_dict.get('index_avg_bucket_size', 'N/A')}",
        f"  Max bucket size    : {metrics_dict.get('index_max_bucket_size', 'N/A')}",
        "",
        "MAPPING STATISTICS",
        f"  Reads processed    : {metrics_dict.get('n_reads_processed', 'N/A')}",
        f"  Primary chains     : {metrics_dict.get('n_primary_chains', 'N/A')}",
        f"  Alignment invocations: {metrics_dict.get('n_alignment_invocations', 'N/A')}",
        "",
        "ACCURACY",
        f"  Correct mappings   : {metrics_dict.get('correct_primary_mappings', 'N/A')}",
        f"  Recall             : {metrics_dict.get('recall', 0):.1%}",
        f"  Mean start error   : {metrics_dict.get('mean_start_error', 'N/A')} bp",
        f"  Mean end error     : {metrics_dict.get('mean_end_error', 'N/A')} bp",
        f"  Mean identity      : {metrics_dict.get('mean_identity', 0):.1%}",
        "",
        "TIMING",
        f"  Total time         : {metrics_dict.get('time_total_s', 'N/A'):.2f}s",
        f"  Reads/sec          : {metrics_dict.get('reads_per_sec', 'N/A')}",
        f"  Bases/sec          : {metrics_dict.get('bases_per_sec', 'N/A')}",
        "",
        "OUTPUTS",
        f"  {cfg.outputs_dir / 'timing_plot.png'}",
        f"  {cfg.outputs_dir / 'bucket_histogram.png'}",
        f"  {cfg.outputs_dir / 'accuracy_plot.png'}",
        f"  {cfg.metrics_json}",
        "=" * 60,
    ]
    write_summary(cfg.summary_txt, lines)
    for line in lines:
        print(line)
    print(f"\n[report] Summary written to {cfg.summary_txt}")


# ---------------------------------------------------------------------------
# Subcommand: run-all
# ---------------------------------------------------------------------------

def cmd_run_all(cfg: Config) -> None:
    """Run the full end-to-end pipeline."""
    t0 = time.perf_counter()
    cmd_generate_data(cfg)
    cmd_build_index(cfg)
    cmd_map(cfg)
    cmd_validate(cfg)
    cmd_report(cfg)
    print(f"\n{'='*60}")
    print(f"[run-all] Total elapsed: {time.perf_counter()-t0:.1f}s")
    print("=" * 60)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="minimap2_sim",
        description="Minimap2-style synthetic genomic mapper (research version v1)",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    # Shared optional args
    def add_common(p):
        p.add_argument("--seed", type=int, default=42, help="Random seed")
        p.add_argument("--num-reads", type=int, default=None,
                       help="Override number of reads")
        p.add_argument("--ref-length", type=int, default=None,
                       help="Override reference length")
        p.add_argument("--k", type=int, default=None, help="k-mer length")
        p.add_argument("--w", type=int, default=None, help="Window size")
        p.add_argument("--max-occ", type=int, default=None,
                       help="Max minimizer occurrence for filtering")

    for name in ["generate-data", "build-index", "map", "validate", "report", "run-all"]:
        sp = subparsers.add_parser(name)
        add_common(sp)

    return parser


def apply_overrides(cfg: Config, args: argparse.Namespace) -> None:
    """Apply CLI overrides to config."""
    if args.seed is not None:
        cfg.random_seed = args.seed
    if getattr(args, "num_reads", None) is not None:
        cfg.num_reads = args.num_reads
    if getattr(args, "ref_length", None) is not None:
        cfg.ref_length = args.ref_length
    if getattr(args, "k", None) is not None:
        cfg.kmer_k = args.k
    if getattr(args, "w", None) is not None:
        cfg.window_w = args.w
    if getattr(args, "max_occ", None) is not None:
        cfg.max_occurrence = args.max_occ


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    cfg = Config()
    apply_overrides(cfg, args)
    cfg.validate()

    dispatch = {
        "generate-data": cmd_generate_data,
        "build-index": cmd_build_index,
        "map": cmd_map,
        "validate": cmd_validate,
        "report": cmd_report,
        "run-all": cmd_run_all,
    }

    fn = dispatch.get(args.command)
    if fn is None:
        print(f"Unknown command: {args.command}")
        sys.exit(1)
    fn(cfg)


if __name__ == "__main__":
    main()
