#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 4 ]]; then
    echo "Usage: $0 assembly.fa repeats.fa jobs outdir" >&2
    exit 2
fi

mkdir -- "$4"
seqkit seq -u "$1" > "$4/assembly.fa"
RepeatMasker -xsmall -pa "$3" -lib "$2" -poly -html -gff -dir "$4" "$4/assembly.fa"
