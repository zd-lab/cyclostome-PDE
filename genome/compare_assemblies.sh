#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 4 ]]; then
    echo "Usage: $0 reference.fa query.fa min_bp outdir" >&2
    exit 2
fi

mkdir -- "$4"
nucmer --mum "$1" "$2" -p "$4/comparison"
delta-filter -i 90 -l "$3" "$4/comparison.delta" > "$4/comparison.filtered.delta"
