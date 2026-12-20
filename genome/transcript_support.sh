#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 5 ]]; then
    echo "Usage: $0 transcripts.fasta swissprot_db_prefix masked.fa threads outdir" >&2
    exit 2
fi

transcripts=$(realpath "$1")
db=$(realpath -m "$2")
reference=$(realpath "$3")
threads=$4
mkdir -- "$5"
cd -- "$5"
cd-hit-est -i "$transcripts" -o transcripts.nr.fasta -c 0.98 -n 10 -T "$threads" -M 0
seqkit seq -m 500 transcripts.nr.fasta > transcripts.nr.500.fa
TransDecoder.LongOrfs -t transcripts.nr.500.fa
blastp -query transcripts.nr.500.fa.transdecoder_dir/longest_orfs.pep \
    -db "$db" -evalue 1e-5 -num_threads "$threads" -outfmt 6 -out blastp_filtered.out
cut -f1 blastp_filtered.out | sort -u | sed 's/\.p.*//g' > blast_supported.ids
[[ -s blast_supported.ids ]] || { echo "No protein hits" >&2; exit 1; }
seqkit grep -f blast_supported.ids transcripts.nr.500.fa > supported.cds
minimap2 -t "$threads" -ax splice -uf -k14 "$reference" supported.cds \
    2> transcripts.log > transcripts.sam
samtools view -bS transcripts.sam | samtools sort -o transcripts.bam
samtools index transcripts.bam
samtools view -f 4 transcripts.bam | cut -f1 | sort -u > unmapped.txt
