# Override any of these on the command line, e.g. `make pipeline REF=/data/hg38.fa THREADS=16`
PYTHON   ?= python3
VENV     ?= .venv
PY       := $(VENV)/bin/python
FASTQ    ?= data/fastq
PANEL    ?= data/panel/OncoPanel_Hotspot_210_Designed.bed
REF      ?= data/reference/hg19.fasta
BAMS     ?= data/align/bam
RESULTS  ?= results
THREADS  ?= 4

RUN := $(PY) run.py --fastq-dir $(FASTQ) --panel $(PANEL) --ref $(REF) --bam-dir $(BAMS) --results-dir $(RESULTS) --threads $(THREADS)

.PHONY: help setup index homopolymers bed align count stats classify all pipeline setup-ml ml ml-predict app test clean clean-all

help: ## Show this help
	@grep -E '^[a-z-]+:.*## ' $(MAKEFILE_LIST) | awk 'BEGIN{FS=":.*## "}{printf "  %-14s %s\n", $$1, $$2}'

setup: $(VENV)/.installed ## Create .venv and install Python deps (bwa/samtools: see README)
$(VENV)/.installed: requirements.txt pyproject.toml
	$(PYTHON) -m venv $(VENV)
	$(PY) -m pip install -q --upgrade pip
	$(PY) -m pip install -q -r requirements.txt -e .
	@touch $@

index: ## Index the reference for bwa and samtools (once, slow for hg38)
	samtools faidx $(REF)
	bwa index $(REF)

homopolymers: setup ## Stage 1: find homopolymers in the panel (warm-up)
	$(RUN) homopolymers

bed: homopolymers ## Final deliverable: results/homopolymer_hotspots.bed (example format)
	$(RUN) bed

align: setup ## Stage 2: FASTQ -> sorted BAM per sample
	$(RUN) align

count: setup ## Stage 3: run-length histogram per sample and homopolymer
	$(RUN) count

stats: setup ## Stage 4: cohort statistics, instability ranking, error-vs-length plot
	$(RUN) stats

classify: setup ## Stage 5: noise / germline / somatic (+ gnomAD/ClinVar lookup; OFFLINE=1 to skip)
	$(RUN) classify $(if $(OFFLINE),--offline)

all: setup ## Run everything on the pre-aligned BAMs: homopolymers, count, stats, classify, bed
	$(RUN) all

pipeline: all ## Alias of `all`

setup-ml: $(VENV)/.installed-ml ## Install the ML bonus deps (LightGBM, SHAP, matplotlib)
$(VENV)/.installed-ml: requirements-ml.txt $(VENV)/.installed
	$(PY) -m pip install -q -r requirements-ml.txt
	@touch $@

ml: setup-ml ## Bonus: learn the noise-prone sequence context -> results/ml/
	$(PY) -m winteromics.ml train --results $(RESULTS) --panel $(PANEL) --ref $(REF) --out $(RESULTS)/ml

ml-predict: setup-ml ## Score homopolymer risk for a new panel: make ml-predict BED=new.bed
	$(PY) -m winteromics.ml predict --bed $(BED) --ref $(REF) --model $(RESULTS)/ml --out $(RESULTS)/ml/predicted_$(notdir $(BED:.bed=)).tsv

app: setup ## Start the Streamlit viewer on results/
	WINTEROMICS_RESULTS=$(RESULTS) $(VENV)/bin/streamlit run app/Home.py

test: setup ## Run unit tests
	$(PY) -m pytest -q

clean: ## Delete pipeline outputs (keeps data/ and .venv)
	find $(RESULTS) -mindepth 1 ! -name .gitkeep -exec rm -rf {} +
	find . -name __pycache__ -type d -prune -exec rm -rf {} +
	rm -rf .pytest_cache

clean-all: clean ## Also delete the virtualenv
	rm -rf $(VENV)
