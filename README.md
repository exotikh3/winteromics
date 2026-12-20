# winteromics: signal or noise at homopolymers

Winter Omics Hackathon, task by ALT: find homopolymer regions in a 210-amplicon cancer panel,
measure how reliably each one is sequenced across samples, and classify the variants seen there
as **sequencing noise**, **germline** (inherited) or **somatic** (tumour-only).

**What it gives you:**

* `results/homopolymer_hotspots.bed`: the deliverable, every homopolymer of the panel with
  its possible length changes, in the organisers' BED format;
* a label for every variant seen at those homopolymers in 67 samples: noise, germline or
  somatic, with the statistical evidence (`results/variants_classified.parquet`);
* a dashboard to explore all of it, and a short write-up of the findings in
  [docs/INTERPRETATION.md](docs/INTERPRETATION.md).

In short: 448 homopolymers; the sequencing error grows with run length (about 1-2% at
4 bp, 30%+ at 8 bp). 99.9% of what looks like a variant is noise. What is left: 1 germline
call (the known pathogenic PTEN frameshift rs121913291), 20 somatic calls (16 in tumour B340,
which looks microsatellite-unstable, and one reviewed call in blood VP_3434) and 5
low-confidence calls.

## Quick start: open the dashboard

The results of the full run are committed, so you need no input data for this:

```bash
git clone https://github.com/exotikh3/winteromics && cd winteromics
make setup        # creates .venv and installs the Python deps (Python 3.10+)
make app          # opens http://localhost:8501
```

| Page | What it shows |
|---|---|
| **Home** | the task, the numbers at a glance, links to each step |
| **1 Homopolymers** | every run of 4+ identical bases in the panel: gene, base, length, position |
| **2 Instability** | how often each run is misread, per run length and per site, tumour vs blood |
| **3 Variant explorer** | one site at a time: the run-length histogram of every sample |
| **4 Classification** | all variants with their label (noise / germline / somatic / low confidence), pie charts, every call on one VAF axis, VAF vs cohort background, a downloadable table |
| **5 ML noise model** | bonus: which sequence context makes a run noisier, with SHAP explanations |

To recompute everything from the sequencing data, put the inputs in place (see
[Input data](#input-data)) and run `make all THREADS=8` (about 6 minutes), see
[Running the pipeline](#running-the-pipeline).

## The domain in five minutes (for engineers)

| Term | What it means here |
|---|---|
| **Reference genome** (`hg19.fasta`) | The "canonical" human DNA string, ~3·10⁹ letters A/C/G/T split by chromosome. Coordinates are `chrom:position`. |
| **Panel / amplicon** (`OncoPanel_Hotspot_210_Designed.bed`) | We don't sequence the whole genome, only 210 short windows (~100-300 bp) in cancer genes. The BED file lists them: `chrom start end amplicon_id`, 0-based, end-exclusive. It has no gene names; those come from the COSMIC hotspot BED (`hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed`, names like `CHP2_BRAF_2`). |
| **Read / FASTQ** | The sequencer (here Ion Torrent) outputs short strings (reads, ~100-200 letters) copied from those windows, plus a quality score per letter. One single-end, uncompressed `.fastq` per sample. Ion Torrent is known for miscounting homopolymers, which is exactly what this task is about. |
| **Alignment / BAM** | Finding where each read sits in the reference (here `minimap2 -ax sr`), then sorting and indexing it (`samtools`), so we can ask "give me all reads over position X" quickly. Think of it as building an index over a log file. |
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
panel BED + hg19 ─▶ homopolymers ───────────────────┴─▶ classify ─▶ variants_classified
```

| Stage | Module | Output (`results/*.parquet`) | Status |
|---|---|---|---|
| 1. Find runs ≥ 4 in the panel (warm-up) | `winteromics/homopolymers.py` | `homopolymers` | **done** |
| 2. Align reads | `winteromics/align.py` | `results/work/bam/*.bam` | not needed: pre-aligned BAMs are in `data/align/bam/` |
| 3. Run-length histogram per sample and site | `winteromics/counting.py` | `per_sample_counts` | **done** |
| 4. Cohort stats and instability ranking | `winteromics/stats.py` | `region_stats` (+ csv, plot) | **done** |
| 5. noise / germline / somatic | `winteromics/classify.py`, `popfreq.py` | `variants_classified` (+ csv) | **done** |
| **Deliverable**: hotspot BED (`make bed`) | `winteromics/hotspot_bed.py` | `results/homopolymer_hotspots.bed` | **done** |
| Bonus: ML on sequence context | `winteromics/ml/` (`make ml`) | `results/ml/` | **done**, see [results/ml/README.md](results/ml/README.md) |

Column contracts for every output live in `winteromics/schemas.py`; the pipeline validates
against them before writing, and the app relies on them.

## Layout

```
run.py                 CLI entry point (one sub-command per stage, or `all`)
winteromics/           pipeline package: config, schemas, io + one module per stage
app/                   Streamlit viewer (read-only over results/)
  Home.py, pages/      1 Homopolymers, 2 Instability, 3 Variant explorer, 4 Classification,
                       5 ML noise model
tests/                 pytest
data/                  inputs, git-ignored (see data/README.md)
results/               outputs of the full run (committed, see below)
```

## Input data

All inputs live in `data/` and are git-ignored (see `data/README.md`). The organisers'
package (`BioHackathon_ALT_2026/`) has the FASTQs, the panel BEDs and the reference; the
pre-aligned BAMs come separately as `align.zip`.

| What | Where | Needed for |
|---|---|---|
| Reference genome, **hg19** | `data/reference/hg19.fasta` (`.fai` is made on first run) | every stage |
| Panel, 210 amplicons | `data/panel/OncoPanel_Hotspot_210_Designed.bed` | every stage |
| COSMIC hotspots (gene names) | `data/panel/hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed` | gene names, `bed`, `classify` |
| Expected output format example | `data/panel/Homopolymer_Hotspots_Example.bed` | reference only |
| **Pre-aligned BAMs** (minimap2, hg19, indexed) | `data/align/bam/{tumor,blood}/<sample>.bam` + `.bam.bai` | `count` and later |
| Alignment QC (optional) | `data/align/qc_summary.tsv`, `data/align/reads_per_amplicon.tsv` | not read by the code |
| Raw reads (optional) | `data/fastq/{tumor,blood}/IonXpress_NNN-<sample>.fastq` | only to re-align (`make align`) |
| Population AF (optional) | `data/population/` | not needed: gnomAD comes from Ensembl VEP online, cached in `results/vep_cache.json` |

Setting it up from the two downloads:

```bash
mkdir -p data/reference data/panel data/fastq
cp BioHackathon_ALT_2026/hg19.fasta data/reference/
cp BioHackathon_ALT_2026/*.bed data/panel/
cp -r BioHackathon_ALT_2026/tumor BioHackathon_ALT_2026/blood data/fastq/   # optional
unzip align.zip -d data/                # -> data/align/bam/{tumor,blood}/*.bam(.bai)
```

38 tumour samples (`B301` … `B403`) and 29 blood samples (`VP_xxxx`). The two sets use
different names; there is no tumour/blood pairing table yet. The BAM read group carries the
sample (`SM`) and the cohort (`LB` = `tumor` / `blood`).

Because the BAMs are already there, the `align` stage can be skipped. Without network access
run `make classify OFFLINE=1` (the committed `results/vep_cache.json` already has the lookups).

## Committed results

The results of the full run on the hackathon data are committed in `results/`, so the
dashboard works straight after `make setup && make app`, without the input data:

| File | What |
|---|---|
| `results/homopolymer_hotspots.bed` | **final deliverable**, organisers' BED format |
| `results/homopolymers.parquet` | the 448 homopolymers of the panel |
| `results/per_sample_counts.parquet` | run-length histograms, every sample x homopolymer |
| `results/region_stats.parquet`, `.csv` | per-site cohort statistics |
| `results/variants_classified.parquet` | noise / germline / somatic call for every variant |
| `results/vep_cache.json` | gnomAD / dbSNP / ClinVar lookups (Ensembl VEP) |
| `results/plots/*.png`, `results/ml/*` | figures and the ML noise model |

`results/variants_classified.csv` (13 MB, the same table as the parquet) is not committed;
`make classify` writes it.

## Running the pipeline

Requirements: Python 3.10+. `bwa` + `samtools` are only needed if you re-align from FASTQ.

```bash
make setup                 # .venv + Python deps
make test

make homopolymers          # stage 1: homopolymers in the panel
make bed                   # final BED in the organisers' format -> results/homopolymer_hotspots.bed
make count THREADS=8       # stage 3: run-length histograms for every BAM in data/align/bam
make stats                 # stage 4: per-site cohort stats + plot
make classify              # stage 5: noise / germline / somatic (OFFLINE=1: no gnomAD lookup)
make all THREADS=8         # everything above + bed, ~6 min
make app                   # http://localhost:8501

make ml                    # bonus: ML noise model -> results/ml/ (installs LightGBM, SHAP)

# paths are overridable
python run.py count --bam-dir /other/bams --threads 16
```

Counting rules (`winteromics/counting.py`, thresholds in `winteromics/config.py`): reads with
MAPQ < 20, secondary, supplementary or duplicate are skipped; a read counts only if it is
aligned across the run plus 3 bases each side and both neighbouring reference bases are
aligned. The read's run length is everything between those neighbours (insertions included);
a read with a different base inside the run is not counted. Base qualities are **not**
filtered: Ion Torrent assigns low qualities exactly at homopolymers.

The final BED follows `data/panel/Homopolymer_Hotspots_Example.bed`: a `bedDetail` track
line, then per homopolymer one line per alternative length (full deletion, -2, -1, +1, +2),
e.g. `chr7 140453131 140453134 <id> REF=TTT;OBS=TT;ANCHOR=A <gene>_<amplicon>`. Coordinates
are 0-based and cover the whole run; ANCHOR is the reference base just before it.

`make help` lists all targets. `make clean` deletes `results/` (the committed results too:
`git checkout results/` brings them back), `make clean-all` also the venv.

## Results

See [docs/INTERPRETATION.md](docs/INTERPRETATION.md) for the findings in plain words.

## Next steps

1. Get the tumour/blood pairing table, then call somatic against the patient's own blood.
2. Check the ML noise model ([results/ml/README.md](results/ml/README.md)) on a second sequencing run before using it for a new panel.
