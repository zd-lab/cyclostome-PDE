#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 6 ]]; then
    echo "Usage: $0 masked.fa proteins.fa merged.bam species outdir threads" >&2
    exit 2
fi

[[ ! -e $5 ]] || { echo "Choose a new output directory" >&2; exit 2; }
braker.pl --genome="$(realpath "$1")" --prot_seq="$(realpath "$2")" \
    --bam="$(realpath "$3")" --species="$4" --workingdir="$(realpath -m "$5")" --threads="$6"
