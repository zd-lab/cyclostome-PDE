from core import *
from statistics import median
import math
directions=("muscle","liver")
rows=[]
for b in range(1,7):
    wd=W/("b%02d"%b);segs=defaultdict(list)
    for s in load(wd/"cbs_segments.tsv"):segs[s["case"],s["chrom"]].append((int(s["first"]),float(s["score"])))
    for v in segs.values():v.sort()
    for q in load(wd/"truth.tsv"):
        if q["tissue"]=="no_spike" and b>1:continue
        a,z=int(q["start"]),int(q["end"]);L=z-a;f=float(q["fraction"]);sg=segs[q["case"],q["chrom"]];ok=float(q["valid"])>=.5;mp=float(q["map30"])
        for t in (directions if f==0 else (q["tissue"],)):
            def covered(offset):
                total=0
                for j,(pos,score) in enumerate(sg):
                    end=sg[j+1][0] if j+1<len(sg) else FAI[q["chrom"]][0]
                    if (score+offset>2 if t=="muscle" else score+offset< -2):total+=max(0,min(z,end)-max(a,pos))
                return total>=.5*L
            called=covered(0)
            kind="native_null" if f==0 else "spiked" if q["spiked"]=="1" else "unspiked_neighbor"
            row=dict(batch=b,case=q["case"],direction=t,chrom=q["chrom"],locus=q["locus"],length=L,depth_fraction=f,kind=kind,valid_fraction=q["valid"],source_mq30_fraction=mp,segment=int(called),supported=int(called and ok))
            rows.append(row)
with gzip.open(O/"low_trials.tsv.gz","wt") as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n");writer.writeheader();writer.writerows(rows)
