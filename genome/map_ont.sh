#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 4 ]]; then
    echo "Usage: $0 testis.fa reads.fastq.gz threads outdir" >&2
    exit 2
fi

mkdir -- "$4"
ngmlr -t "$3" -r "$1" -q "$2" -x ont |
    samtools view -@ "$3" -bS - > "$4/ont.bam"
samtools view -@ "$3" -b -F 2308 -q 5 -o "$4/primary.bam" "$4/ont.bam"
samtools sort -@ "$3" -o "$4/primary.sorted.bam" "$4/primary.bam"
