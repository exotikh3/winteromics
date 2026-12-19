"""Stage 2: align FASTQ reads to the reference -> sorted, indexed BAM per sample.

Thin wrapper around the standard `bwa mem | samtools sort` recipe. Needs `bwa` and
`samtools` on PATH (see environment.yml) and an indexed reference (`make index`).
"""
from __future__ import annotations

import shlex
import subprocess
from pathlib import Path

from winteromics.io import discover_samples


def align_command(sample: str, r1: Path, r2: Path | None, reference: Path, out_bam: Path,
                  threads: int = 4) -> str:
    """Build the shell pipeline for one sample (kept separate so it is easy to test/print)."""
    read_group = f"@RG\\tID:{sample}\\tSM:{sample}\\tPL:ILLUMINA"
    reads = " ".join(shlex.quote(str(p)) for p in (r1, r2) if p is not None)
    # TODO: amplicon data -> do NOT mark duplicates (reads from one amplicon share start/end).
    # TODO: consider primer trimming (e.g. fgbio / samtools ampliconclip) once the primer BED is known.
    return (
        f"bwa mem -t {threads} -R {shlex.quote(read_group)} {shlex.quote(str(reference))} {reads}"
        f" | samtools sort -@ {threads} -o {shlex.quote(str(out_bam))} -"
        f" && samtools index {shlex.quote(str(out_bam))}"
    )


def align_all(fastq_dir: Path, reference: Path, work_dir: Path, threads: int = 4,
              dry_run: bool = False) -> list[Path]:
    """Align every sample found in fastq_dir. Skips samples whose BAM already exists."""
    bam_dir = work_dir / "bam"
    bam_dir.mkdir(parents=True, exist_ok=True)
    bams = []
    for sample, (r1, r2) in discover_samples(fastq_dir).items():
        out_bam = bam_dir / f"{sample}.bam"
        bams.append(out_bam)
        if out_bam.exists():
            continue
        cmd = align_command(sample, r1, r2, reference, out_bam, threads)
        print(cmd)
        if not dry_run:
            subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")
    return bams
