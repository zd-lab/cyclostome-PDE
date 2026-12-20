#!/usr/bin/env bash
# Start from two precomputed canonical 31-mer databases. Use a fresh output directory.
set -euo pipefail
if [[ $# -ne 5 ]]; then
    echo "Usage: $0 TESTIS.jf MUSCLE.jf TESTIS_CUTOFF MUSCLE_CUTOFF OUTPUT_DIR" >&2
    exit 2
fi
scripts=$(cd -- "$(dirname -- "$0")" && pwd)
out=$5
mkdir -- "$out"
jellyfish dump -c "$1" | python "$scripts/filter_kmer.py" /dev/stdin "$out/testis.txt" "$3"
jellyfish dump -c "$2" | python "$scripts/filter_kmer.py" /dev/stdin "$out/muscle.txt" "$4"
cat "$out/testis.txt" "$out/muscle.txt" > "$out/abundant_kmers.txt"
perl "$scripts/kmers_to_fastq.pl" "$out/abundant_kmers.txt" "$out/abundant_kmers.fastq"
velveth "$out/velvet_kmer" 29 -fastq -short "$out/abundant_kmers.fastq"
