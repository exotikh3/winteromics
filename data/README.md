# data/

Nothing in here is committed (see `.gitignore`). Expected layout:

```
data/
  fastq/       <sample>_R1.fastq.gz, <sample>_R2.fastq.gz   (one pair per sample)
  panel/       panel.bed        210 amplicons: chrom, start, end, name/gene (0-based, half-open)
  reference/   hg38.fa          reference genome (+ bwa / samtools indexes made by `make index`)
  population/  (optional) population allele frequencies, e.g. gnomAD extract for the panel regions
```
