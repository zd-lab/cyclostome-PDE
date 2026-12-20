#!/usr/bin/env bash
set -euo pipefail

cat GRC2somatic.all.sum |awk '{if ($8 >= 0.5) print $0}' > GRC2somatic.all.filter.sum
cat braker.longest.gff |awk '{if ($3=="CDS") print $0}'|awk '{print $1"\t"$4"\t"$5}' > braker.cds
cat GRC2somatic.all.filter.sum |awk '{print $2"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7"\t"$1}' > GRC2somatic.all.filter.bed
intersectBed -a GRC2somatic.all.filter.bed -b braker.cds -v > GRC2somatic.all.filter.nocds.bed
