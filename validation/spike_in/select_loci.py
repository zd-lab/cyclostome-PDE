from core import *
rng=random.Random(24501210)
old=load(O/"initial_regions.tsv")
candidates=[r for r in old if r["kind"]=="candidate"]
enrich=defaultdict(list)
for ch,lo,hi,score,n in parts(single(TESTIS_MUSCLE,"*.DNAcopyout.len")):
    if score>2:enrich[ch].append((lo,hi))
def merged(xs):
    out=[]
    for lo,hi in sorted(xs):
        if out and lo<=out[-1][1]:out[-1]=(out[-1][0],max(hi,out[-1][1]))
        else:out.append((lo,hi))
    return out
targets=[r for r in old if r["kind"]=="normalizer"]; kept=0
for j in range(19,27):
    ch="Ebu_jing_chr_"+str(j);seg=merged(enrich[ch]);L=FAI[ch][0]
    old_centers=[(int(r["end"])+int(r["start"]))//2 for r in old if r["kind"]=="calibration" and r["chrom"]==ch]
    grid=list(range(18000,L-18000,2500));rng.shuffle(grid)
    chosen=[]
    for c in old_centers+grid:
        if any(abs(c-s)<35000 for s in chosen):continue
        if not any(lo<=c-10000 and hi>=c+10000 for lo,hi in seg):continue
        if any(v["chrom"]==ch and int(v["start"])<c+15000 and c-15000<int(v["end"]) for v in candidates):continue
        if set(fasta(ch,c-10000,c+10000))-set("ACGT"):continue
        chosen.append(c)
        if c in old_centers:kept+=1
        if len(chosen)==6:break
    assert len(chosen)==6,(ch,len(chosen))
    for i,c in enumerate(chosen,1):
        targets.append(dict(key=f"G{j:02d}_{i:02d}",kind="calibration",chrom=ch,start=c-15000,end=c+15000))
dump("target_regions.tsv",targets,["key","kind","chrom","start","end"])
savej(O/"locus_design.json",dict(loci=48,scaffolds=8,centers_retained_from_initial_calibration=kept,seed=24501210,max_length=20000,lengths=[500,2000,5000,10000,20000]))
print("Selected 48 loci across 8 scaffolds, retaining",kept,"previous centers.",flush=True)
