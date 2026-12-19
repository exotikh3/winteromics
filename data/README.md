# data/

Nothing in here is committed (see `.gitignore`). Expected layout:

```
data/
  fastq/tumor/   IonXpress_NNN-B301.fastq ...     Ion Torrent, single-end, uncompressed (38)
  fastq/blood/   IonXpress_NNN-VP_4251_HS_v2.fastq ...                                (29)
  align/bam/{tumor,blood}/<sample>.bam (+ .bai)  pre-aligned with minimap2 to hg19
  align/qc_summary.tsv, align/reads_per_amplicon.tsv
  panel/         OncoPanel_Hotspot_210_Designed.bed           210 amplicons (hg19, 0-based)
                 hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed  COSMIC hotspots, gene names
                 Homopolymer_Hotspots_Example.bed             expected output format
  reference/     hg19.fasta (+ .fai)
  population/    (optional) population allele frequencies
```
