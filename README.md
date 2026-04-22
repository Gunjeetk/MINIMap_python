# Minimap2-Style Synthetic Genomic Mapper (v1)

A research-oriented Python implementation that faithfully reenacts the core
pipeline stages of [Minimap2](https://github.com/lh3/minimap2) on a fully
synthetic dataset. Built for algorithm study, benchmarking, and future
extension toward GENPIP-style hardware-accelerated pipeline ideas.

---

## Project Purpose

This project exists to:

1. **Study** the Minimap2 pipeline stage-by-stage in clean, readable Python.
2. **Benchmark** each stage independently with fine-grained timing and workload counters.
3. **Validate** algorithmic correctness against ground truth on synthetic data.
4. **Serve as a foundation** for experimenting with GENPIP-style ideas such as
   on-chip accelerators, real-time quality control, pipelined stage overlap, and
   early rejection filters.

---

## Minimap2 Stage Decomposition

```
OFFLINE (run once per reference)
─────────────────────────────────────────────────────
[1] Reference generation / loading
[2] Minimizer extraction from reference
[3] Reference hash-table index construction
[4] Index serialisation → reference_index.pkl

ONLINE (run per read set)
─────────────────────────────────────────────────────
[5]  Read generation / loading
[6]  Query minimizer extraction
[7]  Seed lookup in reference index
[8]  Repetitive minimizer filtering
[9]  Anchor generation  (x=ref_pos, y=query_pos, w=span)
[10] Chaining DP        f(i) = max(wᵢ, max_j[f(j)+a(j,i)−b(j,i)])
[11] Primary/secondary chain selection
[12] Base-level refinement alignment  (banded semi-global DP)
[13] Metrics, validation, plots
```

---

## What Is Implemented (v1)

| Component | Status |
|---|---|
| Synthetic reference generation (random + repeat + low-complexity + tandem) | ✅ |
| Synthetic long-read generation with error model (sub/ins/del) | ✅ |
| Ground truth per read | ✅ |
| 2-bit k-mer encoding + rolling encode | ✅ |
| Canonical (strand-symmetric) k-mer hashing | ✅ |
| Minimizer extraction (sliding window, monotonic deque) | ✅ |
| Reference hash-table index build | ✅ |
| Index serialisation (pickle + JSON meta) | ✅ |
| Minimizer frequency TSV | ✅ |
| Query minimizer extraction | ✅ |
| Seed lookup | ✅ |
| Repetitive minimizer filtering | ✅ |
| Anchor generation + sorting | ✅ |
| Chaining DP with bounded predecessor search | ✅ |
| Chain traceback + interval reconstruction | ✅ |
| Primary/secondary chain selection (query-overlap criterion) | ✅ |
| Empirical MAPQ estimation | ✅ |
| Banded semi-global alignment (linear gap) | ✅ |
| CIGAR-like output | ✅ |
| Stage-wise timing instrumentation | ✅ |
| Workload counters (DP cells, predecessor checks, …) | ✅ |
| Accuracy validation against ground truth | ✅ |
| Plotting (timing / bucket histogram / accuracy) | ✅ |
| Unit tests for all core modules | ✅ |
| CLI (`generate-data`, `build-index`, `map`, `validate`, `report`, `run-all`) | ✅ |

## What Is Intentionally NOT Implemented (v1)

- RNA / spliced mapping
- Graph / pangenome mapping
- SIMD / vectorisation
- GPU kernels
- Multithreading
- Homopolymer compression (ONT-specific)
- Split-read alignment
- Paired-end mapping
- 2-piece affine gap penalty (alignment uses linear gap — marked for replacement)
- Exact Minimap2 MAPQ formula (v1 uses an empirical approximation — documented)

---

## Project Structure

```
minimap2_sim/
├── main.py               ← CLI entry point + pipeline orchestration
├── config.py             ← Central Config dataclass (all tunable params)
├── requirements.txt
├── pyproject.toml
├── README.md
├── synthetic_data/       ← Generated dataset files
│   ├── synthetic_ref.fa
│   ├── synthetic_reads.fastq
│   ├── ground_truth.json
│   ├── reference_index.pkl
│   ├── reference_index_meta.json
│   └── minimizer_frequency.tsv
├── outputs/              ← Pipeline output files
│   ├── anchors.jsonl
│   ├── chains.jsonl
│   ├── alignments.jsonl
│   ├── metrics.json
│   ├── summary.txt
│   ├── timing_plot.png
│   ├── bucket_histogram.png
│   └── accuracy_plot.png
├── src/
│   ├── encoding.py       ← 2-bit DNA encoding, rolling k-mer iterator
│   ├── minimizers.py     ← Minimizer extraction (monotonic deque)
│   ├── data_generation.py← Synthetic reference + read generator
│   ├── index_builder.py  ← Reference hash-table index
│   ├── index_io.py       ← Index serialisation / loading
│   ├── seed_lookup.py    ← Query minimizers, seed lookup, filtering
│   ├── anchors.py        ← Anchor generation + sorting
│   ├── chaining.py       ← Chaining DP + traceback
│   ├── chain_select.py   ← Primary/secondary selection
│   ├── mapq.py           ← MAPQ estimation
│   ├── alignment.py      ← Banded semi-global alignment
│   ├── benchmarking.py   ← PipelineMetrics + StageTimer
│   ├── validation.py     ← Ground-truth comparison
│   ├── io_utils.py       ← JSONL/JSON I/O helpers
│   └── plotting.py       ← Matplotlib plots
└── tests/
    ├── test_encoding.py
    ├── test_minimizers.py
    ├── test_index_builder.py
    ├── test_seed_lookup.py
    ├── test_chaining.py
    └── test_alignment.py
```

---

## How to Run

### Prerequisites

```bash
pip install -r requirements.txt
```

### Step-by-step

```bash
# 1. Generate synthetic reference, reads, and ground truth
python main.py generate-data

# 2. Build the reference minimizer index (offline)
python main.py build-index

# 3. Map all reads (seeds → anchors → chains → alignment)
python main.py map

# 4. Validate against ground truth
python main.py validate

# 5. Generate plots and summary report
python main.py report

# OR: run everything end-to-end
python main.py run-all
```

### CLI overrides

```bash
# Smaller run for quick testing
python main.py run-all --num-reads 500 --ref-length 1000000

# Custom k-mer and window size
python main.py build-index --k 19 --w 15

# Different random seed
python main.py generate-data --seed 1234
```

---

## Expected Outputs

After `run-all`:

| File | Description |
|---|---|
| `synthetic_data/synthetic_ref.fa` | FASTA reference genome |
| `synthetic_data/synthetic_reads.fastq` | FASTQ reads with dummy quality |
| `synthetic_data/ground_truth.json` | True mapping coordinates + mutations per read |
| `synthetic_data/reference_index.pkl` | Serialised hash-table index |
| `synthetic_data/reference_index_meta.json` | Index statistics (human-readable) |
| `synthetic_data/minimizer_frequency.tsv` | Per-minimizer occurrence counts |
| `outputs/anchors.jsonl` | Anchor lists (first 1,000 reads) |
| `outputs/chains.jsonl` | Chain records (first 1,000 reads) |
| `outputs/alignments.jsonl` | Alignment results (first 1,000 reads) |
| `outputs/metrics.json` | All timing, workload, and accuracy metrics |
| `outputs/summary.txt` | Human-readable pipeline summary |
| `outputs/timing_plot.png` | Stage-wise timing bar chart |
| `outputs/bucket_histogram.png` | Index bucket-size histogram |
| `outputs/accuracy_plot.png` | Mapping accuracy summary |

---

## How to Debug

### Inspect anchors for a read

```python
from src.io_utils import read_jsonl
records = read_jsonl("outputs/anchors.jsonl")
print(records[0])  # anchors for read_000000
```

### Inspect chains

```python
records = read_jsonl("outputs/chains.jsonl")
for r in records[:5]:
    print(r)
```

### Inspect alignments

```python
records = read_jsonl("outputs/alignments.jsonl")
print(records[0]["cigar"])
print(records[0]["percent_identity"])
```

### Run unit tests

```bash
pytest tests/ -v
```

### Trace a single read manually

```python
import random
from config import Config
from src.data_generation import load_fasta, load_fastq, load_ground_truth
from src.index_io import load_index
from src.seed_lookup import get_seeds_for_read
from src.anchors import build_anchors
from src.chaining import chain_anchors
from src.chain_select import select_primary_secondary
from src.alignment import align_regions

cfg = Config()
reference = load_fasta(cfg.ref_fasta)
reads = load_fastq(cfg.reads_fastq)
index = load_index(cfg.index_pkl)
truth = load_ground_truth(cfg.ground_truth_json)

read = reads[0]
seeds, n_mins, n_filtered = get_seeds_for_read(read, index, cfg)
print(f"Seeds: {len(seeds)}, minimizers: {n_mins}, filtered: {n_filtered}")

anchors = build_anchors(seeds)
print(f"Anchors: {len(anchors)}")

chains, checks = chain_anchors(anchors, cfg)
chains = select_primary_secondary(chains, cfg)
print(f"Chains: {len(chains)}, best score: {chains[0].score if chains else 0}")

if chains:
    aln = align_regions(reference, read,
                        chains[0].ref_start, chains[0].ref_end,
                        chains[0].query_start, chains[0].query_end, cfg)
    print(f"Identity: {aln.percent_identity:.1%}, CIGAR: {aln.cigar[:50]}...")

print(f"Truth: {truth[0].true_start}–{truth[0].true_end}")
```

---

## Configuration

All parameters live in `config.py`.  Key parameters:

| Parameter | Default | Description |
|---|---|---|
| `ref_length` | 10,000,000 | Reference genome length (bp) |
| `num_reads` | 20,000 | Number of synthetic reads |
| `read_length_mean` | 10,000 | Mean read length |
| `kmer_k` | 15 | k-mer length for minimizers |
| `window_w` | 10 | Minimizer window size |
| `sub_rate` | 0.05 | Substitution error rate |
| `ins_rate` | 0.035 | Insertion error rate |
| `del_rate` | 0.035 | Deletion error rate |
| `max_occurrence` | 500 | Repetitive minimizer filter threshold |
| `chain_max_predecessors` | 50 | Bounded predecessor search window (h) |
| `correct_locus_tolerance` | 500 | bp tolerance for "correct" call |
| `align_band_width` | 100 | Banded DP half-width |

---

## Extending Toward GENPIP-Style Ideas

The modular structure enables several research extensions:

### 1. Real-time quality control module

Insert a QC gate between stages 8 (filtering) and 9 (anchors):
- Reject reads with too few seeds early, before chaining
- Model this as a hardware early-rejection unit

### 2. Pipelined stage overlap

Stages 6–9 are embarrassingly parallel per read. An on-chip accelerator could
pipeline minimizer extraction → seed lookup → filtering → anchor sort as a
streaming datapath.

### 3. Hardware-accelerated chaining

The chaining DP has bounded predecessor lookups (`chain_max_predecessors = h`),
making it amenable to systolic array or FPGA implementation. Replace
`src/chaining.py`'s inner loop with a hardware model.

### 4. Affine gap alignment

Replace `_align_banded()` in `src/alignment.py` with a 2-piece affine gap DP
(as in Minimap2 proper). The `AlignmentResult` return type and `align_regions()`
interface do not need to change.

### 5. MAPQ calibration

Replace `src/mapq.py` with a learned or more faithful Minimap2-formula MAPQ.
The `assign_mapq()` function interface is stable.

---

## Algorithmic Notes and Known Approximations

| Module | Approximation | Status |
|---|---|---|
| `alignment.py` | Linear gap penalty (not 2-piece affine) | Documented, replaceable |
| `mapq.py` | Empirical score-ratio formula (not Minimap2 exact) | Documented, replaceable |
| `chaining.py` | Simplified gap penalty (not exact Minimap2 formula) | Documented, replaceable |
| `data_generation.py` | Independent per-base error model (not correlated runs) | Acceptable for v1 |

---

## References

- Li, H. (2018). Minimap2: pairwise alignment for nucleotide sequences.
  *Bioinformatics*, 34(18), 3094–3100.
- Roberts et al. (2004). Reducing storage requirements for biological sequence comparison.
  *Bioinformatics*, 20(18), 3363–3369.
- Compeau, P. & Pevzner, P. *Bioinformatics Algorithms: An Active Learning Approach*.
- GENPIP: GenPIP genomic sequencing pipeline acceleration framework.
