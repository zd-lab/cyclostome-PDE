"""Summarize the 100% single-copy-equivalent spike-ins. Usage: python summarize.py INPUT_DIR OUTPUT_DIR"""
import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from statistics import median

source, out = map(Path,sys.argv[1:])
out.mkdir(exist_ok=True,parents=True)
def table(name):
    with (source/name).open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))
def write(name, rows):
    with (out/name).open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

lengths=(500,2000,5000,10000,20000)
directions=("muscle","liver")
normalizers=table("normalizer_depths.tsv")
assert len({r["key"] for r in normalizers})==len(normalizers)==36
depths={t:float(median(Fraction(r[t+"_mq5_mean"]) for r in normalizers)) for t in directions}
traits=table("locus_traits_10kb.tsv")
all_loci={r["locus"] for r in traits}
assert len(all_loci)==len(traits)==48 and set(Counter(r["chrom"] for r in traits).values())=={6}
subset=set()
for row in traits:
    assert int(row["length"])==10000
    qualifies=(0.5<=float(row["testis_relative_median"])<=1.5 and
               min(float(row[t+"_on_target_mq30"]) for t in directions)>=0.8)
    assert qualifies==bool(int(row["meets_copy_and_mapping_proxy"]))
    if qualifies:
        subset.add(row["locus"])
assert len(subset)==5
observations=defaultdict(list)
unique=set()
with gzip.open(source/"full_depth_trials.tsv.gz","rt",encoding="utf-8",newline="") as f:
    for r in csv.DictReader(f,delimiter="\t"):
        length=int(r["length"])
        tissue=r["direction"]
        locus=r["locus"]
        assert r["kind"]=="spiked" and float(r["depth_fraction"])==1 and locus in all_loci
        assert tissue in directions and length in lengths
        token=(length,tissue,locus,r["batch"],r["case"])
        assert token not in unique
        unique.add(token)
        recovered=(int(r["segment"])==1 and float(r["valid_fraction"])>=0.5)
        assert recovered==bool(int(r["supported"]))
        observations[tissue,length].append((locus,recovered))
assert len(unique)==1920 and len(observations)==10

stats=[]
limits=[]
for panel, sites in (("A",all_loci),("B",subset)):
    for tissue in directions:
        series=[]
        for length in lengths:
            obs=[(l,ok) for l,ok in observations[tissue,length] if l in sites]
            counts=Counter(l for l,_ in obs)
            assert set(counts)==sites and set(counts.values())=={4}
            hits=sum(ok for _,ok in obs)
            n=len(obs)
            series.append((length,100*hits>=95*n))
            stats.append(dict(panel=panel,spiked_library=tissue,tract_length_bp=length,
                              added_single_copy_equivalents=1,effective_depth_x=depths[tissue],
                              n_loci=len(sites),recovered=hits,trials=n,recovery_pct=100*hits/n))
        first=next((length for i,(length,ok) in enumerate(series) if ok and all(test for _,test in series[i:])),None)
        limits.append(dict(panel=panel,spiked_library=tissue,first_tested_length_bp=first or "",
                           status="reached" if first else "not_reached_through_20000_bp",
                           endpoint="95_percent_observed_recovery"))
write("full_depth_recovery.tsv",stats)
write("full_depth_limits.tsv",limits)
summary=dict(effective_depth=depths,reference_windows=len(normalizers),loci=len(all_loci),
             subset=sorted(subset),resamples_per_locus=4,full_depth_trials=len(unique))
(out/"full_depth_summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
print(f"Recomputed {len(stats)} points and {len(limits)} thresholds from {len(unique)} positive trials.")
