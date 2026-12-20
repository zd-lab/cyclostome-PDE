#!/usr/bin/env bash
set -euo pipefail

for i in {20..27};do cat Ebu_jing_chr_${i}.nocds.above100bp.sum|awk '{print $1"\t"$8}';done > GRC.nocds.above100bp.sum
cat GRC.nocds.above100bp.sum|awk '{if ($2 >= 0.6) print $0}' > GRC.nocds.above100bp.similarityabove0.6.sum
