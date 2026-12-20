#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 longest.gff assembly.fa outdir" >&2
    exit 2
fi

mkdir -- "$3"
gffread "$1" -g "$2" -y "$3/proteins.fa"
gffread "$1" -g "$2" -x "$3/cds.fa"
