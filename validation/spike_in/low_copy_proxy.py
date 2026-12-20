from core import *
from statistics import median
targets=[r for r in load(O/"target_regions.tsv") if r["kind"]=="calibration"]
control=median(float(r["mq5_mean"]) for r in load(O/"depth_testis.tsv") if r["kind"]=="normalizer")
with gzip.open(O/"low_trials.tsv.gz","rt") as stream:
    trials=list(csv.DictReader(stream,delimiter="\t"))
maps={(x["locus"],x["direction"],int(x["length"])):float(x["source_mq30_fraction"]) for x in trials if x["kind"]=="spiked"}
labels=[];fixed=set();perlength=defaultdict(set)
for r in targets:
    ch=r["chrom"];cen=(int(r["start"])+int(r["end"]))//2;lo=cen-10000;hi=cen+10000
    a=np.zeros(20000,dtype=np.int32)
    cmd=["samtools","depth","-r",f"{ch}:{lo+1}-{hi}","-q","0","-Q","5","-g","0x600","-G","0x904",str(I/"testis.bam")]
    for line in sp.check_output(cmd).splitlines():
        c,pos,depth=line.split();j=int(pos)-1-lo
        if 0<=j<len(a):a[j]=int(depth)
    for L in (500,2000,5000,10000,20000):
        d=float(np.median(a[10000-L//2:10000+L//2]))/control
        mm=maps[r["key"],"muscle",L];ll=maps[r["key"],"liver",L]
        yes=.5<=d<=1.5 and min(mm,ll)>=.8
        labels.append(dict(locus=r["key"],chrom=ch,length=L,testis_relative_median=d,muscle_on_target_mq30=mm,liver_on_target_mq30=ll,meets_copy_and_mapping_proxy=int(yes)))
        if yes:perlength[L].add(r["key"])
        if yes and L==10000:fixed.add(r["key"])
dump("low_copy_proxy_loci.tsv",labels)
norm={}
for tissue in ("muscle","liver","testis"):
    for r in load(O/("depth_"+tissue+".tsv")):
        if r["kind"]!="normalizer":continue
        position={k:r[k] for k in ("key","chrom","start","end")}
        row=norm.setdefault(r["key"],position.copy())
        assert all(row[k]==v for k,v in position.items())
        row[tissue+"_mq5_mean"]=r["mq5_mean"]
assert len(norm)==36 and all(len(row)==7 for row in norm.values())
dump("normalizer_depths.tsv",norm.values())
