#!/usr/bin/env bash
set -euo pipefail

cat braker.longest.aa |grep ">"|sed 's/>//g' > braker.longest.id
split -l 200 braker.longest.id -d braker
for i in braker{00..95};do seqkit grep -f ${i} -o ${i}.fa braker.longest.aa;done
makeblastdb -in hagfish_chr20.fa -dbtype nucl -parse_seqids -out chr20
for i in braker{00..95};do echo "tblastn -query ${i}.fa -out chr20_${i}.align -db chr20 -outfmt 6 -num_threads 16";done > braker_chr20.sh
parallel -j "${JOBS:-1}" --verbose --progress :::: braker_chr20.sh
cat chr20_braker*.align > chr20.align
