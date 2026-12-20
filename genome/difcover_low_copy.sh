#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 5 ]]; then
    echo "Usage: $0 profile dif_cover_scripts bam1 bam2 outdir" >&2
    exit 2
fi

# Sample 1 is the numerator. Keep sample order identical to the profile name.
tool=$(realpath "$2")
bam1=$(realpath "$3")
bam2=$(realpath "$4")
[[ -s $bam1 && -s $bam2 && $bam1 != "$bam2" ]] || { echo "Check input BAMs" >&2; exit 2; }
case "$1" in
    Ebu_testis_muscle) read -r a A b B v l AC p <<< "16 150 15 138 500 500 0.923 2" ;;
    Lmo_testis_muscle) read -r a A b B v l AC p <<< "12 114 12 109 1000 500 0.951 2" ;;
    Ebu_muscle_liver) read -r a A b B v l AC p <<< "47 426 50 450 500 500 1.04 2" ;;
    *) echo "Unknown low-copy profile: $1" >&2; exit 2 ;;
esac
mkdir -- "$5"
cd -- "$5"
require_output() {
    [[ -s $1 ]] || { echo "Missing or empty output: $1" >&2; exit 1; }
}
union=sample1_sample2.unionbedcv
printf -v ratio 'sample1_sample2.ratio_per_w_CC0_a%s_A%s_b%s_B%s_v%s_l%s' \
    "$a" "$A" "$b" "$B" "$v" "$l"
dna="$ratio.log2adj_$AC.DNAcopyout"
"$tool/from_bams_to_unionbed.sh" "$bam1" "$bam2"
require_output "$union"
"$tool/from_unionbed_to_ratio_per_window_CC0" \
    -a "$a" -A "$A" -b "$b" -B "$B" -v "$v" -l "$l" "$union"
require_output "$ratio"
"$tool/from_ratio_per_window__to__DNAcopy_output.sh" "$ratio" "$AC"
require_output "$dna"
"$tool/from_DNAcopyout_to_p_fragments.sh" "$dna" "$p"
