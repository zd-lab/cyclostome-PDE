#!/usr/bin/env bash
# Run in a fresh analysis directory with SPIKE_ROOT/inputs prepared as in the README.
set -euo pipefail
: "$SPIKE_ROOT"
SPIKE_ROOT="$(cd "$SPIKE_ROOT" && pwd)"
export SPIKE_ROOT
cd "$(dirname "$0")"
d="$SPIKE_ROOT"
python3 prepare.py
for t in muscle liver testis; do python3 measure.py "$t"; done
python3 select_loci.py
python3 whole_tracks.py
for t in muscle liver; do
    python3 make_bank.py "$t"
    bwa mem -t 14 "$d/inputs/testis.fa" "$d/work/low_${t}_R1.fq" "$d/work/low_${t}_R2.fq" | python3 map_all_grs.py "$t"
done
for b in 1 2 3 4 5 6; do
    python3 low_lod.py "$b"
    Rscript cbs.R "$(printf '%s/work/b%02d' "$d" "$b")"
done
python3 low_results.py
python3 low_copy_proxy.py
python3 extract_inputs.py "$d/outputs" "$d/full_depth"
python3 summarize.py "$d/full_depth" "$d/summary"
python3 plot_recovery.py "$d/summary" "$d/recovery.pdf"
