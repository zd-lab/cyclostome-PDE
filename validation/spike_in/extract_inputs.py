"""Extract full single-copy positive trials and unchanged supporting inputs."""
import csv
import gzip
import shutil
import sys
from pathlib import Path

source, destination = map(Path, sys.argv[1:])
destination.mkdir(parents=True, exist_ok=True)
with gzip.open(source/"low_trials.tsv.gz","rt",encoding="utf-8",newline="") as f:
    reader=csv.DictReader(f,delimiter="\t")
    with gzip.open(destination/"full_depth_trials.tsv.gz","wt",encoding="utf-8",newline="") as out:
        writer=csv.DictWriter(out,fieldnames=reader.fieldnames,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        n=0
        for row in reader:
            if row["kind"]=="spiked" and float(row["depth_fraction"])==1.0:
                writer.writerow(row)
                n+=1
assert n==1920
with (source/"low_copy_proxy_loci.tsv").open(encoding="utf-8",newline="") as f:
    reader=csv.DictReader(f,delimiter="\t")
    with (destination/"locus_traits_10kb.tsv").open("w",encoding="utf-8",newline="") as out:
        writer=csv.DictWriter(out,fieldnames=reader.fieldnames,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        rows=[r for r in reader if int(r["length"])==10000]
        assert len(rows)==48
        writer.writerows(rows)
shutil.copyfile(source/"normalizer_depths.tsv",destination/"normalizer_depths.tsv")
print(f"Extracted {n} full-depth trials.")
