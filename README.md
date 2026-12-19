# winteromics: signal or noise at homopolymers

Winter Omics Hackathon, task by ALT: find homopolymer regions in a 210-amplicon cancer panel,
measure how reliably each one is sequenced across samples, and classify the variants seen there
as **sequencing noise**, **germline** (inherited) or **somatic** (tumour-only).

## The domain in five minutes (for engineers)

| Term | What it means here |
|---|---|
| **Reference genome** (`hg38.fa`) | The "canonical" human DNA string, ~3·10⁹ letters A/C/G/T split by chromosome. Coordinates are `chrom:position`. |
| **Panel / amplicon** (`panel.bed`) | We don't sequence the whole genome, only 210 short windows (~100-300 bp) in cancer genes. The BED file lists them: `chrom start end name`, 0-based, end-exclusive. |
| **Read / FASTQ** | The sequencer outputs millions of short strings (reads, ~150 letters) copied from those windows, plus a quality score per letter. One FASTQ (or an R1/R2 pair) per sample. |
| **Alignment / BAM** | Finding where each read sits in the reference (`bwa`), then sorting and indexing it (`samtools`), so we can ask "give me all reads over position X" quickly. Think of it as building an index over a log file. |
| **Depth** | How many reads cover a position. Panels are deep (hundreds to thousands), which is what lets us see rare tumour mutations. |
| **Homopolymer** | A run of the same letter, e.g. `AAAAAAA`. The task defines it as 4 or more. Sequencers often miscount long runs by ±1, so a read may show 6 or 8 As where the reference has 7. |
| **Indel** | Insertion or deletion. At a homopolymer it's simply "the run is longer/shorter than in the reference". |
| **VAF** | Variant allele fraction: the share of reads at a site that show the variant. |
| **Germline variant** | Inherited, in every cell. Humans have two copies of each chromosome, so VAF is about 50% (one copy, *heterozygous*) or about 100% (both, *homozygous*). Often common in the population. |
| **Somatic variant** | Acquired by the tumour only. VAF can be anything from about 1% to 50% depending on how much tumour is in the sample. Usually rare in the population. |
| **Noise** | The sequencer's own errors. The key trick: noise at a given homopolymer looks **the same in every sample** (say, 3% of reads show −1 everywhere), while real biology shows up in only some samples, at levels far above that background. |
| **Population AF** | How often a variant is seen in large public databases (e.g. gnomAD). Common means probably germline, not cancer. |

So the job is basically: for each long run in the panel, build a histogram of "observed run
length" per sample, learn each site's normal noise level from the whole cohort, and flag
samples that deviate from it at germline-like or somatic-like levels.

## Pipeline

```
FASTQ ─▶ align ─▶ BAM ─┐
                       ├─▶ count ─▶ per_sample_counts ─┬─▶ stats ─▶ region_stats
panel.bed + hg38.fa ─▶ homopolymers ───────────────────┴─▶ classify ─▶ variants_classified
```

| Stage | Module | Output (`results/*.parquet`) | Status |
|---|---|---|---|
| 1. Find runs ≥ 4 in the panel (warm-up) | `winteromics/homopolymers.py` | `homopolymers` | **done** |
| 2. Align reads | `winteromics/align.py` | `results/work/bam/*.bam` | done (untested on real data) |
| 3. Run-length histogram per sample and site | `winteromics/counting.py` | `per_sample_counts` | TODO |
| 4. Cohort stats and instability ranking | `winteromics/stats.py` | `region_stats` | TODO |
| 5. noise / germline / somatic | `winteromics/classify.py` | `variants_classified` | TODO |
| Bonus: ML on sequence context | not started | | |

Column contracts for every output live in `winteromics/schemas.py`; the pipeline validates
against them before writing, and the app relies on them.

## Layout

```
run.py                 CLI entry point (one sub-command per stage, or `all`)
winteromics/           pipeline package: config, schemas, io + one module per stage
app/                   Streamlit viewer (read-only over results/)
  Home.py, pages/      1 Homopolymers, 2 Instability, 3 Variant explorer, 4 Classification
tests/                 pytest
data/                  inputs, git-ignored (see data/README.md)
results/               outputs, git-ignored
```

## Running it

Requirements: Python 3.10+, and `bwa` + `samtools` on PATH for the alignment stage
(`brew install bwa samtools`, `apt install bwa samtools`, or use `environment.yml` with conda).

```bash
make setup                 # .venv + Python deps
make test

# put inputs in data/ (see data/README.md), then:
make index                 # once: index the reference for bwa/samtools
make homopolymers          # warm-up table only
make pipeline              # all stages
make app                   # http://localhost:8501

# paths are overridable
make pipeline REF=/big/disk/hg38.fa FASTQ=/big/disk/fastq THREADS=16
python run.py align --dry-run          # just print the bwa/samtools commands
```

`make help` lists all targets. `make clean` deletes `results/`, `make clean-all` also the venv.

## Next steps

1. Get the real panel BED and check its columns (gene name location) in `io.read_panel_bed`.
2. Implement `counting.observed_run_length` and check it on a few reads by eye (IGV helps).
3. Stats and classification rules; thresholds are in `winteromics/config.py`.
4. Match the output format to the example the organisers will provide.
